#!/bin/bash
# Map archived FE node grants to local devices without printing addresses.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
set -u
cd "$1"
awk 'NF {print $1}' "$CCS_ALLOC_FILE" | sort -u | cmp - nodes
mpirun -np 2 --bind-to none --map-by ppr:1:node -x PATH -x LD_LIBRARY_PATH \
  "$HOME/fusionengine-gate-venv/bin/python" -B -c '
import fcntl
import json
from pathlib import Path
import socket
import struct

host = socket.gethostname().split(".")[0]
index = Path("nodes").read_text().split().index(host)
with socket.socket(socket.AF_INET,socket.SOCK_DGRAM) as sock:
    interfaces = {}
    for _, name in socket.if_nameindex():
        try:
            reply = fcntl.ioctl(sock,0x8915,struct.pack("256s",name.encode()))
        except OSError:
            continue
        interfaces[socket.inet_ntoa(reply[20:24])] = name
    for n in (1,2,4,8):
        d = json.loads(Path(f"bridge-{n}/fe-diagnostics.json").read_text())
        nodes = d["resources"]["allocation"]["nodes"]
        matches = [v["address"] for v in nodes if v["address"] in interfaces]
        assert len(nodes) == 2 and len(matches) == 1
        ip = matches[0]
        print(host, ("da","nn")[index], n, interfaces[ip], "hostname-match", ip==socket.gethostbyname(host), flush=True)
'
echo VERIFIED_ENDPOINTS
