"""Sample the specified job's own SHM servers, pinned away from its ranks."""
import json
import os
from pathlib import Path
import socket
import sys
import time

from ls2_probe import placement


def owner_group(proc, root, arms):
    # A service is only in scope if its launch ancestry identifies this run.
    for _ in range(10):
        if proc.stat().st_uid != os.getuid():
            break
        command = (proc / "cmdline").read_bytes()
        for arm in arms:
            if os.fsencode(root / arm) + b"/" in command:
                return arm
        parent = (proc / "stat").read_text().rsplit(")", 1)[1].split()[1]
        if int(parent) <= 1:
            break
        proc = proc.parent / parent


def find_owner(root, arms):
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid != os.getuid():
                continue
            args = (proc / "cmdline").read_bytes().split(b"\0")
            if args[1:3] != [b"-m", b"fusionengine.dataexchange.shared_memory.server"] or b"--cleanup" in args:
                continue
            arm = owner_group(proc, root, arms)
            if arm:
                return arm, proc
        except OSError:
            continue
    return None, None


def run(root, single=None):
    host = socket.gethostname().split(".")[0]
    assert host in (root / "nodes").read_text().split()
    os.sched_setaffinity(0, {34})
    ticks = os.sysconf("SC_CLK_TCK")
    print("monitor", host, flush=True)
    arms = (single,) if single else ("stock", "bridge")
    while not (root / arms[-1] / "rc").exists():
        if any(p.read_text().strip() not in ("", "0") for p in root.glob("*/rc")):
            break
        if not single and (root / "stock/rc").exists() and not (root / "bridge/begin").exists():
            time.sleep(4)
            continue
        arm, proc = find_owner(root, arms)
        if not proc:
            time.sleep(3)
            continue
        print(host, arm, proc.name, placement(proc), flush=True)
        path = root / f"workers-{arm}-{host}.jsonl"
        try:
            with path.open("a") as out:
                start = None
                i = 0
                while True:
                    st = (proc / "stat").read_text().rsplit(")", 1)[1].split()
                    if st[0] == "Z" or (start and st[19] != start):
                        break
                    start = st[19]
                    sample = dict(t=time.monotonic(), pid=int(proc.name), threads=int(st[17]),
                                  cpu=(int(st[11])+int(st[12])) / ticks)
                    if i % 5 == 0:
                        sample["masks"] = placement(proc)
                    if i % 20 == 0:
                        sample["extension"] = sorted({r.split()[-1] for r in (proc / "maps").read_text().splitlines()
                                                      if "/shared_memory/_buffers." in r})
                    print(json.dumps(sample), file=out, flush=i % 20 == 0)
                    i += 1
                    time.sleep(.05)
        except (FileNotFoundError, ProcessLookupError):
            pass
        if arm == arms[-1]:
            break
        time.sleep(1)


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), sys.argv[2] if len(sys.argv)>2 else None)
