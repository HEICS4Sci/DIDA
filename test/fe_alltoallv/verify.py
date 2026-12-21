"""Check every FE edge, plan generation, direction, and final product."""
import json
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(root, algo):
    events = {}
    for role in ("da", "nn"):
        for rank in range(16):
            path = root / algo / "ranklogs" / f"rank_{role}_{rank}.log"
            lines = path.read_text(errors="replace").splitlines()
            require(any("[a2av] runtime" in line and "FusionEngine-a2av-ffa934d/runtime/" in line
                        for line in lines), f"Unexpected FE runtime: {path}")
            records = [json.loads(line.split("[a2av] event ", 1)[1])
                       for line in lines if "[a2av] event " in line]
            require(len(records) == 4, f"Expected four exchanges: {path}")
            for seq, e in enumerate(records, 1):
                require((e["role"], e["rank"], e["seq"]) == (role, rank, seq)
                        and e["sending"] == ((role == "nn") == (seq % 2 == 1))
                        and e["algorithm"] == algo and e["width"] == 4
                        and len(e["counts"]) == len(e["hashes"]) == 16
                        and e["stages"] == (3 if algo == "gtc3" else 1)
                        and e["generation"] == (1 if seq % 2 else 2)
                        and e["reused"] == (seq > 2), f"Invalid invocation: {path} seq={seq}")
                events[role, rank, seq] = e
    summary = []
    for seq in range(1, 5):
        src, dst = ("nn", "da") if seq % 2 else ("da", "nn")
        total = 0
        for i in range(16):
            tx = events[src, i, seq]
            for j in range(16):
                rx = events[dst, j, seq]
                require(tx["counts"][j] == rx["counts"][i] and tx["hashes"][j] == rx["hashes"][i],
                        f"Wire mismatch {algo} seq={seq} {src}{i}->{dst}{j}")
                total += tx["counts"][j] * tx["width"]
        require(total == 16*69*128*256*4, f"Wrong field size {total}")
        summary.append(dict(seq=seq, direction=f"{src}->{dst}", bytes=total,
                            generation=tx["generation"], reused=tx["reused"],
                            send_max=max(events[src, i, seq]["seconds"] for i in range(16)),
                            recv_max=max(events[dst, i, seq]["seconds"] for i in range(16))))
    return summary


if __name__ == "__main__":
    root = Path(sys.argv[1])
    result = {a: verify(root, a) for a in ("direct", "gtc3")}
    (root / "exchanges.json").write_text(json.dumps(result, indent=2))
    audit = json.loads((root / "audit.json").read_text())
    require(audit["baseline_files"] == 64 and len(audit["arms"]) == 3
            and all(a["ok"] and a["same_as_baseline"] and a["min_pinned_threads"] == 36
                    for a in audit["arms"]), "Placement or output check failed")
    print("PASS: two algorithms x 4 events x 256 matching slices, 64 files per arm")
