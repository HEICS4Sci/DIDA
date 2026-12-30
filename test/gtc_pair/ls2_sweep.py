"""Same DIDA/FE binaries and graph for both owner affinity settings."""
import json
import os
from pathlib import Path
import runpy
import secrets
import socket
import subprocess
import sys
import threading
import time

from ls2_probe import placement

HERE = Path(__file__).resolve().parent


def serve():
    from fusionengine.dataexchange.shared_memory import server
    cfg = json.loads(sys.stdin.readline())
    node = cfg["node"]
    server.initialize(node)
    try:
        svc = server._Server(cfg)
        try:
            thread = threading.Thread(target=svc.serve_forever)
            thread.start()
            print("ready", flush=True)
            sys.stdin.readline()
            svc.shutdown()
            thread.join()
        finally:
            svc.server_close()
    finally:
        server.cleanup(node)
    assert not Path(node["root"]).exists()


def calibrate(comm, path):
    # ls2_clocks runs against both nodes of the existing HMPI world.
    prior = sys.argv
    sys.argv = ["ls2_clocks.py", path]
    try:
        runpy.run_path(str(HERE / "ls2_clocks.py"), run_name="__main__")
    finally:
        sys.argv = prior
    comm.Barrier()


def sample(proc, owner, path, cpus):
    p = Path(f"/proc/{owner.pid}")
    hz = os.sysconf("SC_CLK_TCK")
    mask = ",".join(map(str, cpus))
    start = time.monotonic()
    with path.open("w") as out:
        while proc.poll() is None:
            if time.monotonic()-start > 120:
                proc.terminate()
                raise TimeoutError("Local HMPI failed to exit")
            assert owner.poll() is None
            fields = (p / "stat").read_text().rsplit(")", 1)[1].split()
            m = placement(p)
            if set(m) != {mask}:
                raise RuntimeError(f"Owner affinity {m} differs from {mask}")
            print(json.dumps(dict(t=time.monotonic(), masks=m, threads=int(fields[17]),
                                  cpu=(int(fields[11])+int(fields[12]))/hz)), file=out)
            time.sleep(.025)
    return proc.returncode


def trial(comm, hosts, index, name):
    from fusionengine.dataexchange.references import DataConnectionInfo
    from fusionengine.dataexchange.shared_memory.native import export_environment
    role = ("da", "nn")[index]
    size = int(name.split("-")[1])
    cpus = list(range(607-size, 607))
    gap = os.environ.get("GTC_GAP") == "1"
    if gap:
        assert size == 8
        cpus = ([38*i+28 for i in range(1,16,2)] if name.endswith("-spread")
                else list(range(598,606)))
    allowed = os.sched_getaffinity(0)
    native = name.endswith("-sdk")
    if native:
        from fusionengine.dataexchange.config import SharedMemoryConfig
        from fusionengine.executeflow.resources import _spread_numa_cpus
        from fusionengine.executors.node_service import _interface_ipv4
        config = SharedMemoryConfig(per_node_cpus=size, network_interface=os.environ["GTC_DEVICE"],
                                    per_node_bytes=8*1024**3, max_value_bytes=1024**3, timeout=90.)
        available = tuple(sorted(allowed)[:-1])
        topo = {c: int(next(Path(f"/sys/devices/system/cpu/cpu{c}").glob("node[0-9]*")).name[4:])
                for c in available}
        cpus = list(_spread_numa_cpus(available, config.per_node_cpus, topo))
        if set(cpus) & {38*i for i in range(16)}:
            raise RuntimeError("Dedicated owner CPU overlaps rank binding")
        print("SDK owner", config.network_interface, cpus, [topo[c] for c in cpus], flush=True)
    if not set(cpus+[38*i for i in range(16)]+[35]).issubset(allowed):
        raise RuntimeError("Task and service masks unavailable")
    routing = comm.bcast(secrets.token_hex(32) if not comm.rank else None, root=0)
    with socket.socket() as sock:
        addr = socket.gethostbyname(hosts[index])
        if native:
            addr = _interface_ipv4(config.network_interface)
        elif gap and os.environ.get("GTC_DEVICE"):
            # Resolve just the requested interface, independently on each host.
            import fcntl
            import struct
            device = os.environ["GTC_DEVICE"]
            assert device in ("enp26s0f0", "roh1")
            req = struct.pack("256s", device.encode())
            addr = socket.inet_ntoa(fcntl.ioctl(sock, 0x8915, req)[20:24])
            print("Owner interface", device, "same as hostname", addr == socket.gethostbyname(hosts[index]), flush=True)
        sock.bind((addr, 0))
        node = dict(host=addr, port=sock.getsockname()[1], node_id=f"node-{index}", node_index=index,
                    capacity=(8 if os.environ.get("GTC_SLOT_BENCH") else 2)*1024**3,
                    cookie=secrets.token_hex(32), routing_id=routing,
                    root=f"/dev/shm/fusionengine-gtc-{routing[:24]}-{index}")
        if gap:
            node["directory_keepalive"] = True
        nodes = sorted(comm.allgather(node), key=lambda n:n["node_index"])
    params = dict(nodes=nodes, pool_bytes=sum(n["capacity"] for n in nodes),
                  routing_id=routing, placement="first_writer_fixed")

    def connection(ns):
        return DataConnectionInfo(backend_kind="shared_memory", client_factory="", parameters=params,
                                  namespace=ns, timeout=90., max_value_bytes=1024**3)

    namespace = "gtc:coupled:"+routing
    env = {k:v for k,v in os.environ.items() if not k.startswith(("OMPI_","PMI_","PMIX_"))}
    env.update(export_environment(connection(namespace),connection(namespace+":shared")))
    if gap:
        env["GTC_DIAG"] = str(size)
        if name.endswith("-spread"):
            env["GTC_SPREAD"] = "1"
        else:
            env.pop("GTC_SPREAD", None)
        print(name, hosts[index], role, "owner", cpus, flush=True)
    env.update(FUSIONENGINE_DATA_LOCAL_NODE_ID=node["node_id"],
               FUSIONENGINE_TASK_COLLECTIVE_SIDE=str(index),
               FUSIONENGINE_TASK_COLLECTIVE_MAIN_SIZE="16", FUSIONENGINE_TASK_COLLECTIVE_FOLLOWER_SIZE="16",
               FUSIONENGINE_TASK_WORLD_SIZE="16", DIDA_FE_GTC3_SYNC="event", FE_COMPARE_DIDA_GTC="0")
    cfg = dict(nodes=nodes, node=node, node_index=index, routing_id=routing, timeout=90., max_value_bytes=1024**3)
    server_cmd = ["taskset","-c",",".join(map(str,cpus)), sys.executable,"-B",str(HERE/"ls2_sweep.py"),"--owner"]
    mpi_cmd = ["mpirun","--mca","plm","isolated","--mca","ras","^donau","--bind-to","none",
               "-np","16","bash",str(HERE/"data-rank.sh"),role]
    with subprocess.Popen(server_cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env) as owner:
        try:
            print(json.dumps(cfg), file=owner.stdin, flush=True)
            if owner.stdout.readline().strip() != "ready":
                raise RuntimeError("SHM startup failed")
            comm.Barrier()
            with open(role+"-mpi.log","wb") as stream, subprocess.Popen(
                    mpi_cmd,env=env,cwd="sdk" if name.endswith("-sdk") else "bridge",
                    stdin=subprocess.DEVNULL,stdout=stream,stderr=subprocess.STDOUT) as proc:
                os.sched_setaffinity(0, {35})
                try:
                    rc = sample(proc, owner, Path(role+".jsonl"), cpus)
                finally:
                    os.sched_setaffinity(0, allowed)
            codes = comm.allgather(rc)
            if any(codes):
                raise RuntimeError(f"Replay failed {codes}")
            # Exercise the real producer/consumer pair after data counters
            # and event timing have closed, while both owners are still up.
            if name == "a-8-sdk":
                env.update(export_environment(connection(namespace+":probe"),connection(namespace+":probe-shared")))
                env.update(FUSIONENGINE_TASK_COLLECTIVE_MAIN_SIZE="1", FUSIONENGINE_TASK_COLLECTIVE_FOLLOWER_SIZE="1",
                           FUSIONENGINE_TASK_WORLD_SIZE="1", FUSIONENGINE_ALLTOALLV_SHM_SLOT="1")
            if name in ("a-8-shm", "a-8-sdk"):
                with open(role+"-slot-probe.log", "w") as out:
                    probe = subprocess.run(
                        ["../slot_probe", role], env=dict(env, FUSIONENGINE_TASK_RANK="0"),
                        stdout=out, stderr=subprocess.STDOUT, timeout=45)
                codes = comm.allgather(probe.returncode)
                if any(codes):
                    raise RuntimeError(f"SHM slot probe failed {codes}")
        finally:
            owner.stdin.close()
            if owner.wait(timeout=20):
                raise RuntimeError("SHM cleanup failed")


def run(base):
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    hosts = (base/"nodes").read_text().split()
    index = hosts.index(socket.gethostname().split(".")[0])
    assert comm.size == 2 and sorted(comm.allgather(index)) == [0,1]
    order = sys.argv[2] if len(sys.argv) > 2 else "order"
    for name in (base/order).read_text().split():
        os.chdir(base/name)
        if comm.rank == 0:
            print(time.strftime("%H:%M:%S"), name, flush=True)
        calibrate(comm, "before.json")
        trial(comm, hosts, index, name)
        calibrate(comm, "after.json")
        if not comm.rank:
            Path("rc").write_text("0\n")


if __name__ == "__main__":
    if sys.argv[1] == "--owner":
        serve()
    else:
        run(Path(sys.argv[1]))
