"""Optional, in-process observation of the FE server for the pinned replay only."""
import hashlib
import json
import os
from pathlib import Path
import socket
import struct
import threading
import time


def net(sock):
    # Linux tcp_info, stable initial fields through tcpi_total_retrans.
    data = sock.getsockopt(socket.IPPROTO_TCP, socket.TCP_INFO, 104)
    return [struct.unpack_from("=I", data, n)[0] for n in (24, 68, 80, 100)]


class Probe:
    def __init__(self, server, env, role):
        param = os.environ["GTC_DIAG"]
        count = int(param.rstrip("p"))
        if count not in (1, 2, 4, 8):
            raise ValueError(param)
        self.cpus = set(range(608-count, 608))
        self.role = role
        self.rows = []
        self.keys = {}
        self.traced = param.endswith("p")
        if not self.traced:
            return
        # The service sees a key digest. Only write the logical route to disk.
        for plan, stage, base in (("n2d", 0, 16), ("d2n", 2, 0)):
            for a in range(base, base+16):
                for b in range(16-base, 32-base):
                    key = f"gtc3/data/{plan}/{stage}/{a}/{b}/0"
                    for prefix in ("", env.get("FUSIONENGINE_DATA_KEY_PREFIX", "")):
                        self.keys[hashlib.sha256((prefix+key).encode()).hexdigest()] = [a,b]
        request = server._Request
        read, get, reply, send = request._read_header, request._get, request._reply, server.wire.send
        current = threading.local()

        def header(handler):
            fields = read(handler)
            handler.req_time = time.monotonic()
            return fields

        def record(handler, manager, key, flags):
            row = dict(head=handler.req_time, get=time.monotonic(), edge=self.keys.get(key))
            current.row = row
            try:
                return get(handler, manager, key, flags)
            finally:
                current.row = None
                if "end" in row:
                    self.rows.append(row)

        def answer(handler, status, length=0, body=b"", *, keepalive=False):
            row = getattr(current, "row", None)
            if row is not None and length > 1024**2:
                row.update(ready=time.monotonic(), size=length)
            return reply(handler, status, length, body, keepalive=keepalive)

        def body(sock, buf, deadline):
            row = getattr(current, "row", None)
            if row is None or len(buf) <= 1024**2:
                return send(sock, buf, deadline)
            row.update(net0=net(sock), cpus=sorted(os.sched_getaffinity(0)),
                       tid=threading.get_native_id(), proc=time.process_time(),
                       cpu=time.thread_time(), start=time.monotonic())
            result = send(sock, buf, deadline)
            row.update(end=time.monotonic(), cpu_end=time.thread_time(),
                       proc_end=time.process_time(), net1=net(sock))
            return result

        request._read_header, request._get, request._reply = header, record, answer
        server.wire.send = body

    def observe(self, owner):
        if os.sched_getaffinity(owner.native_id) != self.cpus:
            raise RuntimeError("Wrong server affinity")

    def finish(self):
        if self.traced and (len(self.rows) != 68 or any(set(x["cpus"]) != self.cpus for x in self.rows)):
            raise RuntimeError("Unexpected server payload count or affinity")
        Path(f"service-{self.role}.json").write_text(json.dumps(
            dict(host=socket.gethostname().split(".")[0], cpus=sorted(self.cpus),
                 rows=sorted(self.rows, key=lambda x:x["head"]))))
