"""Validate the five-arm experiment before advancing to another arm."""
from pathlib import Path
import json
import re
import sys


def require(test, reason):
    if not test:
        raise ValueError(reason)


def read(path):
    return path.read_text(errors="replace")


def check(work, arm, ref):
    nodes = read(work.parent.parent / "nodes").split()
    require(len(nodes) == 2 and len(set(nodes)) == 2, "hosts")
    require(read(work / "rc").strip() == "0", "launcher failed")
    require(read(work / "paired-arm").strip() == arm, "arm")
    nml = read(work / "namelists.input")
    row = r"(?m)^.*comm_middleware.*$"
    expected = dict(C="gtc", G="gtc", E="fe", D="dragonhpc", Q="dragonhpc")[arm]
    require(f"comm_middleware = '{expected}'" in nml and
            re.sub(row, "", nml) == re.sub(row, "", read(ref / "namelists.input")), "input")
    numeric = json.loads(read(work / "numeric.json"))
    require(numeric["status"] == "passed" and numeric["matched"] == numeric["files"] == 128
            and numeric["checksums"]["compared"] == 128, "numerical consistency")
    size = 32 if arm in "CG" else 16
    masks, placed, exes = set(), [], set()
    for index, role in enumerate(("da", "nn")):
        for rank in range(16):
            path = work / "ranklogs" / f"rank_{role}_{rank}.log"
            text = read(path)
            mask = f"{38*rank}-{38*rank+19}"
            host = nodes[index]
            require(text.splitlines()[0] == f"role={role} rank={rank} host={host} expected={host} "
                    f"mask={mask} numa={rank} size={size}", f"placement {path.name}")
            exe, = re.findall(r"^paired-exec=(\S+) omp=20 wait=active$", text, re.M)
            require(exe.endswith(f"/noshared_libraries/numa_{rank}/dida.exe"), f"binary {exe}")
            exes.add(exe)
            masks.update(range(38*rank, 38*rank+20))
            placed.append(dict(role=role, rank=rank, host=host, mask=mask, numa=rank, exe=exe))
            count = text.count("[pair-time]")
            require(count == (0 if arm in "CG" else 128), f"pair count {count} in {path.name}")
            if arm == "E" and rank == 0:
                # Log notices during configuration can be filtered before role setup.
                # Check the data operations that ran, not a pre-init mode banner.
                event = "pair-get" if role == "da" else "pair-put"
                require(f"[fe] chk {event} s0/d0" in text, "missing FE tensor exchange")
                if role == "nn":
                    require("[fe] park: work complete" in text, "follower did not finish")
            if role == "da" and rank == 0:
                require("END: DIDA Program" in text, "missing DA completion")
    require(len(exes) == 16 and len(masks) == 320, "NUMA selection")
    info = dict(arm=arm, hosts=nodes, placement=placed, outputs=numeric["matched"],
                checksums=numeric["checksums"]["compared"])
    if arm in "CE":
        owners = {}
        for host in nodes:
            meta = json.loads(read(work / f"owner-{host}.json"))
            cpus = set(meta["cpus"])
            require(meta["host"] == host and len(cpus) == 4 and not masks & cpus,
                    f"owner placement {meta}")
            owners[host] = sorted(cpus)
        info["owners"] = owners
        launcher = read(work / "fe-nodelogs/launch.log")
        require("exit_code=0 cleanup_confirmed=true errors=0" in launcher, "FE launcher cleanup")
        diagnostics = json.loads(read(work / "fe-diagnostics.json"))
        require(diagnostics["cleanup"]["ok"] is True, "FE engine cleanup")
        engine = read(next(work.rglob("engine.log")))
        require("Engine shutdown completed [cleanup_confirmed=true residual=0 errors=0" in engine,
                "FE residual processes")
        if arm == "E":
            require("Main succeeded; terminating followers" in engine and
                    "Workflow finished: 1 CANCELED, 2 DONE" in engine, "FE follower shutdown")
        else:
            require("Workflow finished: 1 DONE" in engine, "MPMD completion")
    else:
        require(json.loads(read(work / "audit.json"))["status"] == "passed", "Dragon cleanup")
    return info


if __name__ == "__main__":
    work = Path(sys.argv[1])
    result = check(work, sys.argv[2], Path(sys.argv[3]))
    (work / "checked.json").write_text(json.dumps(result, indent=2) + "\n")
    print("PLACEMENT_OK", result["arm"], result["hosts"], result.get("owners", ""))
