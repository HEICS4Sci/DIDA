"""Live bridge for FE native MPI programs, limited to the DIDA SHM test.

The native rank stays the process launched by mpirun. The child sees only a
local socket and FE's exported SHM connection, and never initializes MPI.
"""
import asyncio
import hashlib
import json
import os
import socket
import struct
import subprocess
import sys
import time
from urllib.parse import unquote

HEADER = struct.Struct("=6q")


def binding():
    from fusionengine.dataexchange.binding import scoped_connection, task_data_clients
    from fusionengine.dataexchange.references import DataConnectionInfo
    from fusionengine.dataexchange.registry import client_factory_path
    from fusionengine.dataexchange.shared_memory.backend import SharedMemoryDataBackend

    def setting(key):
        return os.environ["FUSIONENGINE_DATA_" + key]

    if setting("BACKEND") != "shared_memory":
        raise ValueError("DIDA adapter requires the FE SHM backend")
    routing = setting("SHM_ROUTING_ID")
    nodes = []
    for i in range(int(setting("SHM_NODE_COUNT"))):
        prefix = f"SHM_NODE_{i}_"
        nodes.append(dict(node_id=setting(prefix + "ID"), root=setting(prefix + "ROOT"),
                          host=setting(prefix + "HOST"), port=int(setting(prefix + "PORT")),
                          cookie=setting(prefix + "COOKIE"), routing_id=routing,
                          capacity=int(setting(prefix + "CAPACITY"))))
    info = DataConnectionInfo(
        backend_kind="shared_memory",
        client_factory=client_factory_path(SharedMemoryDataBackend),
        parameters=dict(nodes=nodes, routing_id=routing, placement="first_writer_fixed",
                        pool_bytes=sum(n["capacity"] for n in nodes)),
        namespace=setting("SHM_SHARED_NAMESPACE"),
        timeout=float(setting("TIMEOUT_SECONDS")),
        max_value_bytes=int(setting("MAX_VALUE_BYTES")),
    )
    namespace = setting("SHM_NAMESPACE")
    scope = unquote(namespace.removeprefix(info.namespace + ":coupled:"))
    if scoped_connection(info, scope).namespace != namespace:
        raise ValueError("Expected the native CoupledTask namespace")
    role = os.environ["DIDA_FE_ROLE"]
    sizes = {"da": int(os.environ["DIDA_DA_STRIDE"]), "nn": int(os.environ["DIDA_AI_TOTAL"])}
    rank = int(os.environ["DIDA_LOCAL_RANK"])
    return task_data_clients(
        info, scope, collective_members=tuple(sizes.items()), task_id=role,
        rank=rank, world_size=sizes[role],
        local_node_id=os.environ.get("FUSIONENGINE_DATA_LOCAL_NODE_ID"),
    )


def receive(sock, data, *, allow_eof=False):
    view = memoryview(data).cast("B")
    left = len(view)
    while left:
        got = sock.recv_into(view[-left:])
        if not got:
            if allow_eof and left == len(view):
                return False
            raise EOFError("Incomplete DIDA exchange")
        left -= got
    return True


async def serve(sock):
    import numpy as np
    from fusionengine.dataexchange import collectives

    algo = os.environ["DIDA_FE_ALGORITHM"]
    if algo not in ("direct", "gtc3"):
        raise ValueError("Expected direct or gtc3")
    print("[a2av] runtime", os.path.realpath(collectives.__file__), flush=True)
    async with binding() as (client, _):
        group = client._collective
        header = bytearray(HEADER.size)
        while receive(sock, header, allow_eof=True):
            rank, size, tx, width, peers, count = HEADER.unpack(header)
            if (rank != int(os.environ["DIDA_LOCAL_RANK"]) or
                    (size, peers) != (group.sizes[group.side], group.sizes[1 - group.side]) or
                    width not in (4, 8) or tx not in (0, 1) or count < 0):
                raise ValueError("MPI rank, role size or precision mismatch")
            raw = bytearray(8 * peers)
            receive(sock, raw)
            counts = struct.unpack(f"={peers}q", raw)
            if min(counts) < 0 or sum(counts) != count:
                raise ValueError("Invalid DIDA element counts")
            data = np.empty(count, dtype=f"f{width}")
            if tx:
                receive(sock, data)
            sender = group.side if tx else 1 - group.side
            old = group.plans.get(sender)
            start = time.perf_counter()
            if tx:
                await client.alltoallv(sendbuf=data, sendcounts=counts, algorithm=algo)
            else:
                await client.alltoallv(recvbuf=data, recvcounts=counts, algorithm=algo)
            elapsed = time.perf_counter() - start
            plan = group.plans[sender]
            hashes = []
            pos = 0
            for n in counts:
                hashes.append(hashlib.sha256(data[pos:pos+n]).hexdigest())
                pos += n
            event = dict(role=os.environ["DIDA_FE_ROLE"], rank=rank, seq=group.sequence,
                         sending=tx, algorithm=algo, stages=len(plan.stages),
                         generation=plan.generation, reused=old is plan, seconds=elapsed,
                         width=width, counts=counts, hashes=hashes)
            print("[a2av] event", json.dumps(event, separators=(",", ":")), flush=True)
            sock.sendall(struct.pack("=q", count))
            if not tx:
                sock.sendall(data)


def launch(args):
    native, worker = socket.socketpair()
    child_env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    subprocess.Popen([sys.executable, __file__, "--serve", str(worker.fileno())],
                     pass_fds=(worker.fileno(),), env=child_env, stdin=subprocess.DEVNULL)
    worker.close()
    native.set_inheritable(True)
    os.environ["DIDA_ALLTOALLV_FD"] = str(native.fileno())
    os.execv(args[0], args)


if __name__ == "__main__":
    if sys.argv[1] == "--serve":
        with socket.socket(fileno=int(sys.argv[2])) as channel:
            asyncio.run(serve(channel))
    else:
        launch(sys.argv[1:])
