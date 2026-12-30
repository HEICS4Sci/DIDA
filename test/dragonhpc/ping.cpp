// Run one "da" and one "nn" process with the same descriptor file as DIDA.
// Exercise the Fortran-facing ABI before starting a full assimilation job.
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <unistd.h>

extern "C" char* dragon_getlasterrstr();
extern "C" int dida_dragon_open(int role, int rank, int nranks, int peers);
extern "C" int dida_dragon_put(const char* key, const void* data, size_t nbytes);
extern "C" int dida_dragon_get(const char* key, void* data, size_t nbytes);
extern "C" int dida_dragon_close();

static int roundtrip(bool da, const char* event, size_t size)
{
    std::string suffix = std::string(event) + "/s0/d0";
    std::string request = "dida/da2nn/" + suffix;
    std::string reply = "dida/nn2da/" + suffix;
    std::vector<uint8_t> expected(size), received(size);
    for (size_t i = 0; i < size; ++i)
        expected[i] = uint8_t(17 * i + 31 * (i >> 8) + (i >> 16));

    if (da && dida_dragon_put(request.c_str(), expected.data(), size)) return 1;
    if (dida_dragon_get((da ? reply : request).c_str(), received.data(), size)) return 1;
    for (size_t i = 0; i < size; ++i) {
        const uint8_t want = da ? expected[i] ^ 0xa5 : expected[i];
        if (received[i] != want) {
            std::fprintf(stderr, "ping %s %s byte %zu: got %u, expected %u\n",
                         da ? "da" : "nn", event, i, unsigned(received[i]), unsigned(want));
            return 1;
        }
    }
    if (!da) {
        for (auto& byte : received) byte ^= 0xa5;
        if (dida_dragon_put(reply.c_str(), received.data(), size)) return 1;
    }
    std::printf("[dragon-ping] role=%s event=%s checked_bytes=%zu\n", da ? "da" : "nn", event, size);
    std::fflush(stdout);
    return 0;
}

int main(int argc, char** argv)
{
    if (argc != 2 || (std::strcmp(argv[1], "da") && std::strcmp(argv[1], "nn"))) {
        std::fprintf(stderr, "usage: ping da|nn\n");
        return 2;
    }
    char host[256]{};
    if (gethostname(host, sizeof(host) - 1) != 0) return 3;
    const bool da = std::strcmp(argv[1], "da") == 0;
    if (dida_dragon_open(da ? 0 : 1, 0, 1, 1)) {
        const auto* detail = dragon_getlasterrstr();
        if (detail) std::fprintf(stderr, "open: %.2000s\n", detail);
        return 4;
    }
    int rc = roundtrip(da, "layout", 256);
    if (!rc) rc = roundtrip(da, "ts0", 552 * 1024);
    if (dida_dragon_close()) return 5;
    if (rc) return 6;
    std::printf("DRAGON_PING_OK role=%s host=%s\n", argv[1], host);
    return 0;
}
