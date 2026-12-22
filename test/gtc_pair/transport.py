"""Run the two native DIDA MPI tasks with FE SHM only, inside a Donau allocation.

The worker protocol travels over the allocation's SSH channels. The broker
holds no data and never stages the node credentials in rank logs or files.
"""
import json
import os
from pathlib import Path
import secrets
import select
import shlex
import socket
import subprocess
import sys
import threading
import time


def send(stream, value):
    stream.write(json.dumps(value)+"\n")
    stream.flush()


def receive(stream, timeout=120):
    if not select.select([stream],[],[],timeout)[0]:
        raise TimeoutError("Missing worker response")
    value = stream.readline()
    if not value:
        raise RuntimeError("Worker connection closed")
    return json.loads(value)


def follower_parked():
    # DIDA writes this marker only after all NN ranks have finalized their
    # exchange and entered the task barrier. Replay ranks return normally.
    path = Path("ranklogs/rank_nn_0.log")
    summary = Path("dida-nn.summary")
    return (summary.is_file() and summary.stat().st_size > 0 and path.is_file() and
            "[fe] park: work complete, waiting for engine termination" in
            path.read_text(errors="replace"))


def worker(index):
    from fusionengine.dataexchange.references import DataConnectionInfo
    from fusionengine.dataexchange.shared_memory import server
    from fusionengine.dataexchange.shared_memory.native import export_environment

    role = ("da","nn")[index]
    host = socket.gethostname().split(".")[0]
    expected = os.environ["DIDA_"+role.upper()+"_HOST"]
    threads = int(os.environ["OMP_NUM_THREADS"])
    allowed = sorted(os.sched_getaffinity(0))
    used = {38*r+c for r in range(16) for c in range(threads)}
    if host != expected or not used.issubset(allowed) or allowed[-1] in used:
        raise RuntimeError("Incorrect placement of "+role)
    # Reserve the endpoint while both workers exchange descriptors.
    with socket.socket() as port:
        addr = socket.gethostbyname(host)
        port.bind((addr,0))
        send(sys.stdout,dict(host=addr,port=port.getsockname()[1]))
        config = receive(sys.stdin)
    nodes = config["nodes"]
    node = nodes[index]
    if node["host"] != addr or not node["root"].startswith("/dev/shm/fusionengine-gtc-"):
        raise RuntimeError("Invalid test endpoint")
    params = dict(nodes=nodes, pool_bytes=sum(n["capacity"] for n in nodes),
                  routing_id=node["routing_id"], placement="first_writer_fixed")
    def description(ns):
        return DataConnectionInfo(backend_kind="shared_memory",client_factory="",
                                  parameters=params,namespace=ns,timeout=300.,
                                  max_value_bytes=1024**3)
    env = os.environ.copy()
    env.update(export_environment(description(config["namespace"]),
                                  description(config["namespace"]+":shared")))
    env.update(FUSIONENGINE_DATA_LOCAL_NODE_ID=node["node_id"],
               FUSIONENGINE_TASK_COLLECTIVE_SIDE=str(index),
               FUSIONENGINE_TASK_COLLECTIVE_MAIN_SIZE="16",
               FUSIONENGINE_TASK_COLLECTIVE_FOLLOWER_SIZE="16",
               FUSIONENGINE_TASK_WORLD_SIZE="16")
    settings = dict(node=node, nodes=nodes, node_index=index, routing_id=node["routing_id"],
                    max_value_bytes=1024**3, timeout=300.)
    # Same last available service core on both nodes. Restore the worker's
    # original cpuset before launching MPI. All server threads inherit this core.
    probe = None
    mask = {allowed[-1]}
    if os.getenv("GTC_DIAG"):
        from service_probe import Probe
        probe = Probe(server, env, role)
        mask = probe.cpus
        if not mask.issubset(allowed) or mask & used:
            raise RuntimeError("Incorrect service CPU allocation")
    os.sched_setaffinity(0,mask)
    server.initialize(node)
    try:
        with server._Server(settings) as service:
            owner = threading.Thread(target=service.serve_forever,args=(0.1,),daemon=True)
            owner.start()
            if probe:
                probe.observe(owner)
            os.sched_setaffinity(0,allowed)
            try:
                send(sys.stdout,"ready")
                if receive(sys.stdin)!="start":
                    raise RuntimeError("Missing start")
                launcher = Path(__file__).resolve().with_name("data-rank.sh")
                cmd=["mpirun","--mca","plm","isolated","--mca","ras","^donau",
                     "--bind-to","none","-np","16","bash",str(launcher),role]
                with open(role+"-mpi.log","wb") as f:
                    proc=subprocess.Popen(cmd,env=env,stdin=subprocess.DEVNULL,stdout=f,
                                          stderr=subprocess.STDOUT,start_new_session=True)
                    try:
                        until=time.monotonic()+900
                        done=parked=False
                        while proc.poll() is None:
                            if time.monotonic()>until:
                                raise RuntimeError("DIDA run timed out")
                            if select.select([sys.stdin],[],[],.25)[0]:
                                if index!=1 or done or receive(sys.stdin)!="main-complete":
                                    raise RuntimeError("Unexpected worker control message")
                                done=True
                            if done and follower_parked():
                                # Only this launcher's own parked NN mpirun.
                                # Let HMPI terminate its ranks and collect them.
                                proc.terminate()
                                proc.wait(60)
                                parked=True
                                break
                    finally:
                        if proc.poll() is None:
                            proc.terminate()
                            try:
                                proc.wait(15)
                            except subprocess.TimeoutExpired:
                                proc.kill()
                                proc.wait()
                send(sys.stdout,dict(rc=proc.returncode,host=host,role=role,service_cpu=allowed[-1],parked=parked))
                if receive(sys.stdin,930)!="stop":
                    raise RuntimeError("Missing stop")
            finally:
                service.shutdown()
                owner.join()
        if probe:
            probe.finish()
    finally:
        server.cleanup(node)
    send(sys.stdout,dict(clean=not Path(node["root"]).exists()))


def run():
    here=Path(__file__).resolve().parent
    work=Path.cwd()
    root=work.parent.parent
    hosts=(root/"nodes").read_text().split()
    if len(set(hosts))!=2 or len(hosts)!=2 or root.name!="run-"+os.environ["CCS_JOB_ID"]:
        raise RuntimeError("Two assigned hosts required")
    jobs=[]
    try:
        for i,h in enumerate(hosts):
            command=shlex.join(["bash",str(here/"data-worker.sh"),str(work),str(i)])
            jobs.append(subprocess.Popen(["ssh","-T","-o","BatchMode=yes","-o","ConnectTimeout=12",
                "-o","StrictHostKeyChecking=yes","-o","UserKnownHostsFile="+str(root/"primary.keys"),
                h,command],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True))
        routing=secrets.token_hex(32)
        nodes=[]
        for i,p in enumerate(jobs):
            n=receive(p.stdout)
            n.update(node_id=f"node-{i}",node_index=i,capacity=2*1024**3,
                     cookie=secrets.token_hex(32),routing_id=routing,
                     root=f"/dev/shm/fusionengine-gtc-{routing[:24]}-{i}")
            nodes.append(n)
        for p in jobs:
            send(p.stdin,dict(nodes=nodes,namespace="gtc:coupled:"+routing))
        for p in jobs:
            if receive(p.stdout)!="ready":
                raise RuntimeError("SHM not ready")
        for p in jobs:
            send(p.stdin,"start")
        application=(work/"dida_env.sh").is_file()
        waiting={p.stdout:p for p in jobs}
        status={}
        while waiting:
            active=select.select(list(waiting),[],[],940)[0]
            if not active:
                raise TimeoutError("DIDA did not exit")
            for f in active:
                result=receive(f)
                print(result,flush=True)
                if application and result["role"]=="nn":
                    if not result["parked"] or "da" not in status:
                        raise RuntimeError("NN did not park after a successful main")
                elif result["rc"] or result["parked"]:
                    raise RuntimeError("DIDA rank group failed")
                elif application:
                    send(jobs[1].stdin,"main-complete")
                status[result["role"]]=result
                waiting.pop(f)
        for p in jobs:
            send(p.stdin,"stop")
        for p in jobs:
            if not receive(p.stdout)["clean"] or p.wait(60):
                raise RuntimeError("SHM cleanup failed")
        Path("transport.json").write_text(json.dumps(dict(roles=status,clean=True,kind="fe-shm")))
    finally:
        for p in jobs:
            p.stdin.close()
        for p in jobs:
            try:
                p.wait(60)
            except subprocess.TimeoutExpired:
                p.terminate()
                p.wait()


if __name__=="__main__":
    if len(sys.argv)==2:
        worker(int(sys.argv[1]))
    else:
        run()
