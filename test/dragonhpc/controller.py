"""A Dragon process owns each MPI task, including failure propagation and cleanup."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time

import dragon
from dragon.data.ddict.ddict import DDict
from dragon.native.machine import System
from dragon.native.process import Process
from dragon.native.queue import Queue


def run_task(script, directory, mode, role, expected):
    here = socket.gethostname().split(".")[0]
    if here != expected:
        raise RuntimeError(f"{role}: expected {expected}, got {here}")
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("OMPI_", "PMIX_", "PMI_", "OPAL_", "DRAGON_", "PBS_"))}
    site = json.loads(env.pop("DIDA_SITE_MCA"))
    env.update({key: site[key] for key in ("PATH", "LD_LIBRARY_PATH", "OPAL_PREFIX")})
    if role == "gtc":
        env = {k: v for k, v in env.items() if not k.startswith(("CCS_", "DONAU_"))}
        env.update(site)
    else:
        for key in ("DRAGON_ATTACH_DIR", "DRAGON_ATTACH_TOKEN"):
            env[key] = os.environ[key]
        if not (Path(env["DRAGON_ATTACH_DIR"]) / "attach_info.txt").is_file():
            raise RuntimeError(f"No local Dragon attach descriptor on {here}")
    work = Path(directory)
    with (work / f"{role}.mpi.log").open("w") as log:
        proc = subprocess.run(["bash", script, mode, role], cwd=directory, env=env,
                              stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                              timeout=720)
    (work / f"{role}.rc").write_text(f"{proc.returncode}\n")
    if proc.returncode:
        raise RuntimeError(f"{role} mpirun exited with {proc.returncode}")


def make_store(mode, hosts, policies, stack):
    if mode.removesuffix("-ping") == "ddict":
        dd = DDict(managers_per_node=None, n_nodes=None, policy=[policies[h] for h in hosts],
                   managers_per_policy=1, total_mem=1024**3)
        stack.callback(dd.destroy)
        managers = [n.hostname.split(".")[0] for n in dd.manager_nodes]
        if sorted(managers) != hosts:
            raise RuntimeError(f"Wrong manager placement: {managers}")
        print(f"DDict managers={managers}", flush=True)
        # Keep manager order as reported by Dragon, independent of sorted host names.
        return dd.serialize() + " " + " ".join(str(managers.index(h)) for h in hosts) + "\n"
    descriptors = []
    placements = []
    receivers = 1 if mode.endswith("-ping") else 16
    for role, host in enumerate(hosts):
        indices = set()
        for rank in range(receivers):
            queue = Queue(maxsize=64, policy=policies[host])
            stack.callback(queue.close)
            indices.add(queue.node)
            descriptors.append(f"{role} {rank} {queue.serialize()}\n")
        if len(indices) != 1:
            raise RuntimeError(f"Unexpected Queue indices {indices}")
        placements.append(indices.pop())
    if len(set(placements)) != 2:
        raise RuntimeError(f"Both groups of queues on one host: {placements}")
    print(f"Queue receivers={len(descriptors)} nodes_by_role={placements}", flush=True)
    return "".join(descriptors)


def run():
    mode, batch, directory, *hosts = sys.argv[1:]
    os.chdir(directory)
    os.umask(0o077)
    policies = {p.host_name.split(".")[0]: p for p in System().hostname_policies()}
    if sorted(policies) != hosts:
        raise RuntimeError(f"Allocation differs from Dragon: {hosts}, {policies}")
    script = str(Path(__file__).resolve().with_name("task.sh"))
    with ExitStack() as stack:
        jobs = [("gtc", batch)]
        if mode.removesuffix("-ping") in ("ddict", "queue"):
            jobs = list(zip(("da", "nn"), hosts))
            data = make_store(mode, hosts, policies, stack)
            path = Path("descriptors")
            with path.open("x") as f:
                stack.callback(path.unlink, missing_ok=True)
                f.write(data)
        processes = {}
        try:
            for role, node in jobs:
                worker = Process(target=run_task, policy=policies[node], cwd=directory,
                                 args=(script, directory, mode, role, node))
                worker.start()
                processes[role] = worker
                print(f"DRAGON_START role={role} host={node} puid={worker.puid} index={worker.node}", flush=True)
            deadline = time.monotonic() + 745
            while processes:
                for role, worker in list(processes.items()):
                    rc = worker.join(timeout=0.5)
                    if rc is not None:
                        del processes[role]
                        print(f"DRAGON_END role={role} rc={rc}", flush=True)
                        if rc != 0 or Path(f"{role}.rc").read_text().strip() != "0":
                            raise RuntimeError(f"{role} failed")
                if time.monotonic() >= deadline:
                    raise TimeoutError("MPI task deadline expired")
        finally:
            for worker in processes.values():
                if worker.is_alive:
                    worker.terminate()
                worker.join(timeout=5)
        if mode == "probe":
            actual = sorted(Path(f"probe.{i}").read_text().strip() for i in range(2))
            if actual != hosts:
                raise RuntimeError(f"HMPI probe placement: {actual}")
    print(f"DIDA_DRAGON_OK mode={mode} hosts={hosts}", flush=True)


if __name__ == "__main__":
    run()
