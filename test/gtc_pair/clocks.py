"""Estimate peer CLOCK_MONOTONIC minus the Donau batch clock over SSH."""
import json
from pathlib import Path
import socket
import subprocess
import sys
from time import monotonic


def hostname():
    return socket.gethostname().split(".")[0]


def serve():
    print(hostname(), flush=True)
    for _ in sys.stdin:
        print(monotonic(), flush=True)


def measure(host, known):
    if host == hostname():
        return {"at": monotonic(), "offset": 0.0, "rtt": 0.0}
    args = ["ssh", "-T", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10",
            "-o", "StrictHostKeyChecking=yes", "-o", "UserKnownHostsFile=" + str(known),
            host, sys.executable, str(Path(__file__).resolve()), "--serve"]
    with subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as proc:
        if proc.stdout.readline().strip() != host:
            proc.kill()
            raise ValueError(host)
        samples = []
        for _ in range(48):
            begin = monotonic()
            proc.stdin.write("tick\n")
            proc.stdin.flush()
            peer = float(proc.stdout.readline())
            end = monotonic()
            midpoint = (begin + end) / 2
            samples.append({"at": midpoint, "offset": peer-midpoint, "rtt": end-begin})
        proc.stdin.close()
        if proc.wait(timeout=15):
            raise RuntimeError(host)
    return min(samples, key=lambda r: r["rtt"])


if __name__ == "__main__":
    if sys.argv[1] == "--serve":
        serve()
    else:
        root = Path(sys.argv[1])
        print(json.dumps({h: measure(h, root/"primary.keys")
                          for h in (root/"nodes").read_text().split()}))
