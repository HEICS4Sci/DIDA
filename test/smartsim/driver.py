#!/usr/bin/env python3
"""SmartSim launcher for the DIDA DA+NN coupled experiment (lingsheng dsub).

One SmartSim Experiment (launcher="local", official SmartSim v0.8.0) owns:
  - an Orchestrator database (redis-server + RedisAI module) on the primary
    node, bound to the compute-network interface;
  - two mpirun tasks through the same dida_rank_wrapper.sh the FusionEngine
    launch uses (DA 16 ranks on the primary node, NN 16 ranks on the
    secondary node via the inter-node ssh tree).

The DA task is the workflow main: when it completes, the driver stops the
parked NN follower and then the database. Every phase is timed into
sr-result.json next to this driver.
"""
import json
import os
import socket
import sys
import time
from pathlib import Path

from smartsim import Experiment

RANKS_PER_TASK = 16


def local_ip() -> str:
    probe = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    try:
        probe.connect(("10.0.0.1", 1))
        return probe.getsockname()[0]
    except OSError:
        return socket.gethostbyname(socket.gethostname())
    finally:
        probe.close()


def db_interface(ip: str) -> str:
    """SmartSim v0.8.0 wants an interface NAME; resolve the one holding ip."""
    import psutil

    for name, addrs in psutil.net_if_addrs().items():
        for addr in addrs:
            if addr.address == ip:
                return name
    return "lo"


def alloc_nodes() -> list[str]:
    """Unique host list from the dsub allocation file (sorted like the FE worker)."""
    alloc = os.environ.get("CCS_ALLOC_FILE")
    if alloc and os.path.isfile(alloc):
        with open(alloc) as handle:
            nodes = sorted({line.split()[0] for line in handle if line.split()})
        if nodes:
            return nodes
    raw = os.environ.get("SR_NODES", "")
    return [n for n in raw.split(",") if n]


def main() -> int:
    work = Path(os.environ["DIDA_WORK_DIR"]).resolve()
    namelist = os.environ["DIDA_NMLIST"]
    mpirun = os.environ.get("MPIEXEC_BIN", "mpirun")
    wrapper = str(work / "dida_rank_wrapper.sh")
    port = int(os.environ.get("SR_DB_PORT", "6799"))
    nodes = alloc_nodes()
    if len(nodes) < 2:
        print(f"[sr-driver] need two nodes, got {nodes}", file=sys.stderr)
        return 2
    da_node = os.environ.get("SR_DA_NODE", nodes[0])
    nn_node = os.environ.get("SR_NN_NODE", nodes[1])
    if da_node not in nodes or nn_node not in nodes or da_node == nn_node:
        print(f"[sr-driver] invalid SR_DA_NODE/SR_NN_NODE {da_node}/{nn_node} "
              f"for {nodes}", file=sys.stderr)
        return 2
    ip = local_ip()

    times = {"t_wall_start": time.time()}
    (work / "sr-exp").mkdir(parents=True, exist_ok=True)
    exp = Experiment("dida-smartsim", exp_path=str(work / "sr-exp"), launcher="local")

    # ---- database -------------------------------------------------------
    db = exp.create_database(port=port, interface=db_interface(ip))
    t0 = time.time()
    exp.start(db)
    times["t_db_ready"] = round(time.time() - t0, 3)
    address = db.get_address()[0]
    print(f"[sr-driver] db ready in {times['t_db_ready']}s at {address}", flush=True)

    def make_task(name: str, role: str, host: str):
        settings = exp.create_run_settings(
            exe=mpirun,
            exe_args=["--host", f"{host}:{RANKS_PER_TASK}",
                      "--np", str(RANKS_PER_TASK),
                      wrapper, role, namelist],
        )
        settings.update_env({"SSDB": address})
        return exp.create_model(name, settings)

    da = make_task("dida_da", "da", da_node)
    nn = make_task("dida_nn", "nn", nn_node)

    # ---- launch ----------------------------------------------------------
    t0 = time.time()
    exp.start(da, nn, block=False)
    times["t_launch"] = round(time.time() - t0, 3)
    print(f"[sr-driver] tasks launched in {times['t_launch']}s "
          f"(da@{da_node} nn@{nn_node})", flush=True)

    # ---- run to DA completion -------------------------------------------
    terminal = {"Completed", "Failed", "Cancelled"}

    def status_name(model, timeout: float = 15.0) -> str:
        """Best-effort status via SmartSim, guarded by a hard timeout.

        The DA completion signal of record is the file marker below; this
        query only annotates the result and must never wedge the driver.
        """
        import concurrent.futures

        def query() -> str:
            value = exp.get_status(model)[0]
            raw = value.name if hasattr(value, "name") else str(value)
            return raw.replace("STATUS_", "")

        try:
            with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
                future = pool.submit(query)
                return future.result(timeout=timeout)
        except Exception as error:  # noqa: BLE001 - diagnostics only
            return f"StatusQueryError:{type(error).__name__}"

    da_log = work / "ranklogs" / "rank_da_0.log"

    def da_done_file() -> bool:
        try:
            return "DIDA elapsed time" in da_log.read_text(errors="ignore")
        except FileNotFoundError:
            return False

    t0 = time.time()
    status_da = "Running"
    ticks = 0
    while True:
        if da_done_file():
            status_da = status_name(da) or "Completed"
            break
        ticks += 1
        if ticks % 15 == 0:
            print(f"[sr-driver] waiting for DA... {round(time.time()-t0)}s "
                  f"(smartsim says: {status_name(da)})", flush=True)
        time.sleep(2.0)
    times["t_da_run"] = round(time.time() - t0, 3)
    print(f"[sr-driver] da finished: {status_da} after {times['t_da_run']}s", flush=True)

    rc = 0 if da_done_file() else 1
    status_nn = "Running"
    t0 = time.time()
    try:
        import numpy as np
        from smartredis import Client

        Client(address=address, cluster=False).put_tensor(
            "dida/sr/stop", np.asarray([1.0], dtype=np.float64))
        print("[sr-driver] stop key published", flush=True)
    except Exception as error:  # noqa: BLE001 - diagnostics only
        print(f"[sr-driver] stop-key publish issue: {error}", file=sys.stderr)
    deadline = time.time() + 120
    while time.time() < deadline:
        status_nn = status_name(nn)
        if status_nn in terminal:
            break
        time.sleep(2.0)
    times["t_nn_stop"] = round(time.time() - t0, 3)
    if status_nn not in terminal:
        try:
            exp.stop(nn)
            status_nn = status_name(nn)
        except Exception as error:  # noqa: BLE001 - diagnostics only
            print(f"[sr-driver] nn stop issue: {error}", file=sys.stderr)
            status_nn = "StopError"
    print(f"[sr-driver] nn finished: {status_nn} after {times['t_nn_stop']}s", flush=True)
    times["t_wall"] = round(time.time() - times["t_wall_start"], 3)

    try:
        exp.stop(db)
    except Exception as error:  # noqa: BLE001 - diagnostics only
        print(f"[sr-driver] db stop issue: {error}", file=sys.stderr)

    result = {
        "ok": rc == 0,
        "da_status": status_da,
        "nn_status": status_nn,
        "nodes": {"da": da_node, "nn": nn_node, "db": ip},
        "db_address": address,
        "times": times,
    }
    (work / "sr-result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"[sr-driver] done ok={result['ok']} times={times}", flush=True)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
