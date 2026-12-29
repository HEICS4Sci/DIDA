"""Validate the active-wait SHM CPU comparison inside its Donau allocation."""
import fcntl
import json
from pathlib import Path
import socket
import struct


DEVICE = "enp26s0f0"
OMP = {"OMP_WAIT_POLICY": "active", "OMP_NUM_THREADS": "20",
       "OMP_PROC_BIND": "close", "OMP_PLACES": "cores"}


def check(condition, *details):
    if not condition:
        raise ValueError(details)


def load(path):
    return json.loads(Path(path).read_text())


def network(after):
    """Verify each node's actual FE address, recording only interface names."""
    host = socket.gethostname().split(".")[0]
    with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as sock:
        request = struct.pack("256s", DEVICE.encode())
        addr = socket.inet_ntoa(fcntl.ioctl(sock, 0x8915, request)[20:24])
    check(addr == socket.gethostbyname(host), host, "unexpected host interface")
    if after:
        nodes = load("fe-diagnostics.json")["resources"]["allocation"]["nodes"]
        check(len(nodes) == 2 and sum(n["address"] == addr for n in nodes) == 1,
              host, "unmatched FE address")
    counters = {}
    for line in Path("/proc/net/dev").read_text().splitlines()[2:]:
        name, values = line.split(":", 1)
        words = values.split()
        counters[name.strip()] = [int(words[0]), int(words[8])]
    return dict(device=DEVICE, fe_address_checked=after, rx_tx=counters)


def verify():
    arm = Path.cwd().name
    hosts = Path("../nodes").read_text().split()
    baseline, final = load("before.json"), load("after.json")
    owner = list(range(586, 590) if arm.endswith("-shared") else range(602, 606))
    expected_mask = ",".join(map(str, owner))
    evidence = {}
    for role, host in zip(("da", "nn"), hosts):
        first, last = baseline[host]["network"], final[host]["network"]
        check(first["device"] == last["device"] == DEVICE and last["fe_address_checked"], host, DEVICE)
        delta = {k: [x-y for x, y in zip(v, first["rx_tx"][k])]
                 for k, v in last["rx_tx"].items() if k in first["rx_tx"]}
        check(min(delta[DEVICE]) >= 4*138*2**20, host, "insufficient traffic", delta)
        samples = [json.loads(line) for line in Path(f"../workers-{arm}-{host}.jsonl").read_text().splitlines()]
        observed = {m for s in samples for m in s.get("masks", {})}
        check(len(samples) > 100 and len({s["pid"] for s in samples}) == 1
              and observed == {expected_mask}, host, observed, expected_mask)
        check(any(s.get("extension") for s in samples), host, "missing native owner")
        for i in range(16):
            path = Path(f"evidence/{role}-{i}.probe.log")
            probe, *history = [json.loads(line) for line in path.read_text().splitlines()]
            check((probe["host"], probe["role"], probe["rank"]) == (host, role, i), path)
            check(probe["omp"] == OMP and probe["exe"].endswith(f"/numa_{i}/dida.exe"), path)
            mask = set(range(i*38, i*38+20))
            teams = [set(h["rank_masks"]) for h in history if "rank_masks" in h]
            check(teams and any(set(map(str, mask)) <= team for team in teams), path, "OpenMP team")
            check(all(int(c) in mask for team in teams for entry in team for c in entry.split(",")),
                  path, "rank migrated")
            log = Path(f"ranklogs/rank_{role}_{i}.log").read_text(errors="replace")
            check(log.count("[gtc-clock]") == 8 and "[gtc-overflow]" not in log, role, i)
        evidence[role] = dict(host=host, owner=owner, samples=len(samples), omp=OMP,
                              device=DEVICE, rx_tx_bytes=delta)
    d = load("fe-diagnostics.json")
    result = dict(ok=d["ok"], clean=d["cleanup"]["ok"], mode=d["mode"], nodes=d["nodes"],
                  cpus=d["cpus_per_rank"], elapsed=d["elapsed_seconds"])
    check(result["ok"] and result["clean"] and result["mode"] == "coupled"
          and result["cpus"] == 20 and result["nodes"] == 2, result)
    check(len(Path("fields.sha256").read_text().splitlines()) == 128, "field count")
    for f in ("dida.summary", "dida-nn.summary"):
        check(Path(f).stat().st_size > 0, f)
    # Avoid shipping raw FE runtime/config snapshots, which may contain secrets.
    lines = set()
    logs = [Path("log.err"), Path("log.out"), *Path("fe-logs").rglob("*.log")]
    if d.get("log_dir"):
        log_dir = Path(d["log_dir"]).resolve()
        if log_dir.is_relative_to(Path.cwd()):
            logs.extend(log_dir.rglob("*.log"))
    for path in set(logs):
        for line in path.read_text(errors="replace").splitlines():
            if any(s in line for s in ("Granted physical resources [owner=control:",
                                       "Granted physical resources [owner=data-service ",
                                       "Engine shutdown completed [cleanup_confirmed=")):
                lines.add(line)
    Path("grants.log").write_text("\n".join(sorted(lines))+"\n")
    Path("measured.json").write_text(json.dumps(result)+"\n")
    Path("verification.json").write_text(json.dumps(evidence)+"\n")
    print("VERIFIED", arm, hosts, expected_mask, DEVICE, "active", flush=True)


if __name__ == "__main__":
    verify()
