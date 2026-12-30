"""Record the actual FE SHM owner process mask without changing affinity."""
import json
import os
from pathlib import Path
import socket
import sys

argv = getattr(sys, "orig_argv", ())
if (tuple(argv[1:3]) == ("-m", "fusionengine.dataexchange.shared_memory.server")
        and "--config" in argv and "--cleanup" not in argv):
    host = socket.gethostname().split(".")[0]
    work = Path(__file__).resolve().parent.parent
    info = {"host": host, "cpus": sorted(os.sched_getaffinity(0)), "pid": os.getpid()}
    with (work / f"owner-{host}.json").open("x") as stream:
        json.dump(info, stream)
