"""Record only the benchmark's PID, placement and CPU usage. Run beside a rank."""
import json
import os
from pathlib import Path
import socket
import sys
import time


def service():
    for p in Path("/proc").glob("[0-9]*"):
        try:
            if p.stat().st_uid != os.getuid():
                continue
            cmd = (p / "cmdline").read_bytes().split(b"\0")
            if b"fusionengine.dataexchange.shared_memory.server" not in cmd:
                continue
            if os.fsencode(Path.cwd().parents[1]) in b" ".join(cmd) or (p / "cwd").resolve().is_relative_to(Path.cwd().parents[1]):
                return p
        except OSError:
            continue


def placement(p):
    tasks = list((p / "task").iterdir())
    masks = {}
    for tid in tasks:
        try:
            mask = ",".join(map(str, sorted(os.sched_getaffinity(int(tid.name)))))
            masks[mask] = masks.get(mask, 0) + 1
        except ProcessLookupError:
            continue
    return masks


def emit(**fields):
    print(json.dumps(dict(t=time.monotonic(), **fields)), flush=True)


def sample():
    pid, role, rank, binary = sys.argv[1:]
    p = Path("/proc") / pid
    target = Path(binary).resolve()
    ticks = os.sysconf("SC_CLK_TCK")
    for _ in range(300):
        if (p / "exe").resolve() == target:
            break
        time.sleep(.1)
    else:
        raise RuntimeError("rank did not exec expected binary")
    extra = {}
    if os.environ.get("GTC_VERIFY_ACTIVE") == "1":
        names = {b"OMP_WAIT_POLICY", b"OMP_NUM_THREADS", b"OMP_PROC_BIND", b"OMP_PLACES"}
        extra["omp"] = {key.decode(): value.decode() for raw in (p / "environ").read_bytes().split(b"\0")
                        for key, _, value in [raw.partition(b"=")] if key in names}
    emit(host=socket.gethostname().split(".")[0], pid=int(pid), role=role, rank=int(rank),
         exe=str(target), cpus=sorted(os.sched_getaffinity(int(pid))), **extra)
    owner = service() if rank == "0" and os.getenv("DIDA_FE_ROLE") else None
    if owner:
        emit(owner=int(owner.name), masks=placement(owner))
    i = 0
    while True:
        if i % 50 == 0:
            if (p / "exe").resolve() != target:
                return
            emit(rank_masks=placement(p))
        if owner:
            fields = (owner / "stat").read_text().rsplit(")", 1)[1].split()
            emit(cpu=(int(fields[11])+int(fields[12])) / ticks, threads=int(fields[17]),
                 **({"masks": placement(owner)} if i % 10 == 0 else {}))
        elif i >= 300:
            return
        i += 1
        time.sleep(.1)


if __name__ == "__main__":
    try:
        sample()
    except (FileNotFoundError, ProcessLookupError):
        pass
