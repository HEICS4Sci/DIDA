// One client per MPI rank. The Python controller owns the dictionary or the
// receiver queues until both MPI jobs have detached. Only descriptors and
// manager IDs use the job-private file; layouts and arrays travel via Dragon.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <dragon/ddict.h>
#include <dragon/ext_attach.h>
using std::cerr;  // Dragon 0.15.0 queue.hpp uses unqualified cerr.
#include <dragon/queue.hpp>

namespace {
using Bytes = std::vector<uint8_t>;
using Message = dragon::SerializableVector<uint8_t, 0>;
using Inbox = dragon::Queue<Message>;
using Clock = std::chrono::steady_clock;

struct Client {
    int role = -1, rank = -1, nranks = 0, peers = 0;
    bool external = false, dictionary = false;
    dragonExtAttachDescr_t runtime{};
    dragonDDictDescr_t dd{};
    dragonDDictDescr_t tx{}, rx{};
    bool tx_attached = false, rx_attached = false;
    bool queue_flush = true;
    std::unique_ptr<Inbox> input;
    std::vector<std::unique_ptr<Inbox>> outputs;
    std::map<std::string, Bytes> pending;
    size_t puts = 0, gets = 0, sent = 0, received = 0;
    timespec_t timeout{600, 0};
};

Client client;

void require(bool ok, const char* why)
{
    if (!ok) throw std::runtime_error(why);
}

bool setting(const char* name, bool fallback)
{
    const char* value = std::getenv(name);
    if (!value) return fallback;
    if (std::strcmp(value, "0") == 0) return false;
    if (std::strcmp(value, "1") == 0) return true;
    throw std::runtime_error(std::string(name) + " must be 0 or 1");
}

void check(dragonError_t rc, const char* op)
{
    if (rc != DRAGON_SUCCESS) throw dragon::DragonError(rc, op);
}

template<class Action>
int guarded(const char* op, const char* key, Action action)
{
    try {
        action();
        return 0;
    } catch (const dragon::DragonError& e) {
        std::fprintf(stderr, "[dragon-error] role=%d rank=%d %s %s: %s (%d, %s)\n",
                     client.role, client.rank, op, key, e.err_str(), int(e.rc()), dragon_get_rc_string(e.rc()));
        if (e.tb()) std::fprintf(stderr, "[dragon-trace] %.3000s\n", e.tb());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "[dragon-error] role=%d rank=%d %s %s: %s\n",
                     client.role, client.rank, op, key, e.what());
    } catch (...) {
        std::fprintf(stderr, "[dragon-error] role=%d rank=%d %s %s: unexpected exception\n",
                     client.role, client.rank, op, key);
    }
    std::fflush(stderr);
    return 1;
}

// All messages, including the two layout tables, are single-consumer.
// A complete key ends in /s<zero-based source>/d<zero-based destination>.
int peer_for(const std::string& key, bool sending)
{
    auto pos = key.rfind("/s");
    int src = -1, dst = -1;
    char extra;
    require(pos != std::string::npos && key.size() < 160 &&
            std::sscanf(key.c_str() + pos, "/s%d/d%d%c", &src, &dst, &extra) == 2,
            "expected a /s<src>/d<dst> suffix");
    int peer = sending ? dst : src;
    require((sending ? src : dst) == client.rank && peer >= 0 && peer < client.peers,
            "message rank mismatch");
    return peer;
}

void attach_queues(std::istream& input)
{
    client.outputs.resize(client.peers);
    int role, rank;
    std::string descriptor;
    while (input >> role >> rank >> descriptor) {
        require((role == 0 || role == 1) && rank >= 0 &&
                rank < (role == client.role ? client.nranks : client.peers), "bad queue role or rank");
        if (role == client.role && rank != client.rank) continue;
        auto& slot = role == client.role ? client.input : client.outputs[rank];
        require(!slot, "duplicate Queue descriptor");
        slot = std::make_unique<Inbox>(descriptor.c_str(), nullptr);
    }
    require(client.input && std::all_of(client.outputs.begin(), client.outputs.end(),
            [](const auto& q) { return bool(q); }), "missing Queue descriptor");
}

// One queue per receiver. Arrival order across senders can differ from the
// order in which Fortran unpacks peer tiles. Preserve the complete event key.
void queue_put(int dst, const std::string& key, const void* data, size_t size)
{
    Bytes wire(key.size() + 1 + size);
    std::memcpy(wire.data(), key.c_str(), key.size() + 1);
    std::memcpy(wire.data() + key.size() + 1, data, size);
    client.outputs[dst]->put(Message(std::move(wire)), STREAM_CHANNEL_IS_MAIN_FOR_BUFFERED_SEND,
                             nullptr, 0, client.queue_flush, &client.timeout);
}

void queue_get(const std::string& key, void* data, size_t size)
{
    auto deadline = Clock::now() + std::chrono::seconds(client.timeout.tv_sec);
    while (!client.pending.count(key)) {
        auto left = deadline - Clock::now();
        require(left > Clock::duration::zero(), "Queue receive deadline expired");
        timespec_t wait{std::chrono::duration_cast<std::chrono::seconds>(left).count() + 1, 0};
        Bytes wire = client.input->get(&wait).val();
        auto sep = std::find(wire.begin(), wire.end(), uint8_t{0});
        require(sep != wire.end() && sep != wire.begin(), "malformed Queue header");
        std::string incoming(wire.begin(), sep);
        peer_for(incoming, false);
        require(client.pending.size() < size_t(2 * client.peers + 1), "too many out-of-order messages");
        require(client.pending.emplace(incoming, Bytes(sep + 1, wire.end())).second, "duplicate Queue key");
    }
    auto item = client.pending.find(key);
    require(item->second.size() == size, "Queue size mismatch");
    std::memcpy(data, item->second.data(), size);
    client.pending.erase(item);
}

void attach_dictionary(std::istream& input)
{
    std::string descriptor, extra;
    int managers[2];
    require(bool(input >> descriptor >> managers[0] >> managers[1]) && !(input >> extra),
            "expected DDict descriptor and DA/NN manager IDs");
    require((managers[0] == 0 && managers[1] == 1) || (managers[0] == 1 && managers[1] == 0),
            "invalid DDict manager placement");
    const int local = managers[client.role], peer = managers[1 - client.role];
    const bool local_write = setting("DIDA_DRAGON_LOCAL_WRITE", false);
    check(dragon_ddict_attach(descriptor.c_str(), &client.dd, &client.timeout), "DDict attach");
    client.dictionary = true;
    uint64_t actual;
    check(dragon_ddict_local_manager(&client.dd, &actual), "query local DDict manager");
    require(actual == static_cast<uint64_t>(local), "DDict manager differs from role placement");
    if (local_write) {
        // The two roles live on different hosts. Both the PUT and consuming
        // POP must target the sender's manager, bypassing normal key routing.
        check(dragon_ddict_manager(&client.dd, &client.tx, local), "select local DDict writer");
        client.tx_attached = true;
        check(dragon_ddict_manager(&client.dd, &client.rx, peer), "select peer DDict reader");
        client.rx_attached = true;
    }
    std::printf("[dragon-policy] role=%d rank=%d mode=ddict local_write=%d local_manager=%d peer_manager=%d\n",
                client.role, client.rank, int(local_write), local, peer);
}

struct Request {
    dragonDDictRequestDescr_t id{};
    bool active = false;
    ~Request() { if (active) dragon_ddict_finalize_request(&id); }
    void start(const dragonDDictDescr_t& dd, const char* key, const timespec_t* timeout)
    {
        check(dragon_ddict_create_request_with_timeout(&dd, &id, timeout), "create DDict request");
        active = true;
        check(dragon_ddict_write_bytes(&id, std::strlen(key),
              reinterpret_cast<uint8_t*>(const_cast<char*>(key))), "write DDict key");
    }
    void finish()
    {
        active = false;
        check(dragon_ddict_finalize_request(&id), "finalize DDict request");
    }
};

void dict_put(const char* key, const void* data, size_t size)
{
    Request req;
    req.start(client.tx_attached ? client.tx : client.dd, key, &client.timeout);
    check(dragon_ddict_put(&req.id), "DDict put");
    check(dragon_ddict_write_bytes(&req.id, size,
          static_cast<uint8_t*>(const_cast<void*>(data))), "write DDict value");
    req.finish();
}

void dict_get(const char* key, void* data, size_t size)
{
    auto deadline = Clock::now() + std::chrono::seconds(client.timeout.tv_sec);
    int backoff_ms = 1;
    for (;;) {
        auto left = deadline - Clock::now();
        require(left > Clock::duration::zero(), "DDict pop deadline expired");
        timespec_t wait{std::chrono::duration_cast<std::chrono::seconds>(left).count() + 1, 0};
        Request req;
        req.start(client.rx_attached ? client.rx : client.dd, key, &wait);
        auto rc = dragon_ddict_pop(&req.id);
        if (rc == DRAGON_KEY_NOT_FOUND) {
            req.finish();
            std::this_thread::sleep_for(std::chrono::milliseconds(backoff_ms));
            backoff_ms = std::min(100, backoff_ms * 2);
            continue;
        }
        check(rc, "DDict pop");
        size_t total = 0;
        for (;;) {
            uint8_t extra;
            size_t n = 0;
            // The final one-byte probe requires EOT; do not silently truncate.
            auto dst = total < size ? static_cast<uint8_t*>(data) + total : &extra;
            rc = dragon_ddict_read_bytes_into(&req.id, total < size ? size - total : 1, &n, dst);
            if (rc == DRAGON_EOT) break;
            check(rc, "read DDict value");
            require(n > 0 && n <= size - total, "DDict overlong or empty value");
            total += n;
        }
        require(total == size, "DDict short value");
        req.finish();
        return;
    }
}

int release()
{
    client.input.reset();
    client.outputs.clear();
    int rc = 0;
    // Directed handles are separate clients. Close them before the base
    // handle, including when open failed halfway through creating them.
    if (client.rx_attached)
        rc |= guarded("detach", "DDict reader", [] { check(dragon_ddict_detach(&client.rx), "detach reader"); });
    if (client.tx_attached)
        rc |= guarded("detach", "DDict writer", [] { check(dragon_ddict_detach(&client.tx), "detach writer"); });
    if (client.dictionary)
        rc |= guarded("detach", "DDict", [] { check(dragon_ddict_detach(&client.dd), "DDict detach"); });
    if (client.external) {
        rc |= guarded("detach", "runtime", [] {
            dragonExtDetachErr_t remote{};
            check(dragon_ext_detach(&client.runtime, &client.timeout, &remote), "external detach");
            require(remote == DRAGON_EXT_DETACH_SUCCESS, "external detach refused");
        });
    }
    if (client.external) ::unsetenv("DRAGON_MY_PUID");
    client = Client{};
    return rc;
}
} // namespace

extern "C" int dida_dragon_open(int role, int rank, int nranks, int peers)
{
    if (client.rank >= 0) return 1;
    client.role = role;
    client.rank = rank;
    client.nranks = nranks;
    client.peers = peers;
    int rc = guarded("open", "", [&] {
        require((role == 0 || role == 1) && rank >= 0 && rank < nranks && peers > 0, "bad rank or role");
        const char* path = std::getenv("DIDA_DRAGON_DESCRIPTORS");
        const char* mode = std::getenv("DRAGON_EXCHANGE");
        require(path && mode, "missing descriptor path or DRAGON_EXCHANGE");
        std::ifstream descriptors(path);
        require(descriptors.good(), "cannot open descriptor file");
        if (const char* seconds = std::getenv("DIDA_DRAGON_TIMEOUT")) {
            char* end;
            long value = std::strtol(seconds, &end, 10);
            require(value > 0 && value <= 86400 && !*end, "bad DIDA_DRAGON_TIMEOUT");
            client.timeout.tv_sec = value;
        }
        {
            dragonExtRegisterErr_t remote{};
            auto status = dragon_ext_attach(nullptr, &client.timeout, &remote, &client.runtime);
            if (status != DRAGON_SUCCESS)
                std::fprintf(stderr, "[dragon-error] external registration status=%d\n", int(remote));
            check(status, "external attach");
            client.external = true;
            // Dragon 0.15 returns the assigned process id on the attach handle.
            // Its process-local channel API also looks up this environment key.
            dragonP_UID_t puid{};
            check(dragon_ext_get_puid(&client.runtime, &puid), "get PUID");
            require(::setenv("DRAGON_MY_PUID", std::to_string(puid).c_str(), 1) == 0,
                    "cannot export assigned Dragon process id");
        }
        if (std::strcmp(mode, "ddict") == 0) {
            attach_dictionary(descriptors);
        } else if (std::strcmp(mode, "queue") == 0) {
            client.queue_flush = setting("DIDA_DRAGON_QUEUE_FLUSH", true);
            attach_queues(descriptors);
            std::printf("[dragon-policy] role=%d rank=%d mode=queue flush=%d\n",
                        role, rank, int(client.queue_flush));
        } else {
            throw std::runtime_error("expected DRAGON_EXCHANGE=ddict|queue");
        }
        std::printf("[dragon-open] role=%d rank=%d mode=%s external=%d\n", role, rank, mode, int(client.external));
        std::fflush(stdout);
    });
    if (rc) release();
    return rc;
}

extern "C" int dida_dragon_put(const char* key, const void* data, size_t nbytes)
{
    return guarded("put", key ? key : "", [&] {
        require(key && data && nbytes > 0 && (client.input || client.dictionary), "invalid put");
        int peer = peer_for(key, true);
        if (client.dictionary) dict_put(key, data, nbytes);
        else queue_put(peer, key, data, nbytes);
        ++client.puts;
        client.sent += nbytes;
    });
}

extern "C" int dida_dragon_get(const char* key, void* data, size_t nbytes)
{
    return guarded("get", key ? key : "", [&] {
        require(key && data && nbytes > 0 && (client.input || client.dictionary), "invalid get");
        peer_for(key, false);
        if (client.dictionary) dict_get(key, data, nbytes);
        else queue_get(key, data, nbytes);
        ++client.gets;
        client.received += nbytes;
    });
}

extern "C" int dida_dragon_close()
{
    if (client.rank < 0) return 0;
    std::printf("[dragon-close] role=%d rank=%d puts=%zu gets=%zu sent=%zu received=%zu pending=%zu\n",
                client.role, client.rank, client.puts, client.gets, client.sent,
                client.received, client.pending.size());
    std::fflush(stdout);
    int rc = client.pending.empty() ? 0 : 1;
    return rc | release();
}
