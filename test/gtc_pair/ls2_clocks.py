"""Align the two monotonic clocks with a minimum-RTT HMPI ping-pong."""
import json
from pathlib import Path
import sys
from time import monotonic

from mpi4py import MPI

from clocks import assignment

comm = MPI.COMM_WORLD
assert comm.size == 2
layout = assignment()
if sys.argv[2:] == ["1"]:
    from ls2_shared import network
    layout["network"] = network(sys.argv[1] == "after.json")
layouts = comm.allgather(layout)
assert layouts[0]["host"] != layouts[1]["host"]
samples = []
for _ in range(128):
    if comm.rank:
        comm.recv(source=0)
        comm.send(monotonic(), dest=0)
    else:
        begin = monotonic()
        comm.send(None, dest=1)
        peer = comm.recv(source=1)
        end = monotonic()
        at = (begin + end) / 2
        samples.append(dict(at=at, rtt=end-begin, offset=peer-at))
if not comm.rank:
    best = min(samples, key=lambda s: s["rtt"])
    layouts[0].update(at=best["at"], offset=0, rtt=0)
    layouts[1].update(best)
    names = [r["host"] for r in layouts]
    print("HMPI nodes", names, "available CPUs", [len(r["cpus"]) for r in layouts])
    assert set(names) == set(Path("../nodes").read_text().split())
    Path(sys.argv[1]).write_text(json.dumps(dict(zip(names, layouts)))+"\n")
