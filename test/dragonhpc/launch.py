"""Dragon 0.15.0 launcher using the Donau allocation and site HMPI."""
import json
import os
from pathlib import Path
import re
import secrets
import socket
import sys
from importlib.metadata import version

import psutil
from dragon.infrastructure import facts
from dragon.launcher.launch_selector import main


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    mode, batch, *hosts = sys.argv[1:]
    if len(set(hosts)) != 2 or batch not in hosts or version("dragonhpc") != "0.15.0":
        raise RuntimeError("Expected two Donau hosts and DragonHPC 0.15.0")
    addr = socket.gethostbyname(socket.gethostname())
    nic, = [name for name, addrs in psutil.net_if_addrs().items()
            if name != "lo" and any(a.family == socket.AF_INET and a.address == addr for a in addrs)]
    os.environ["DRAGON_FE_EXTERNAL_IP_ADDR"] = addr
    offset = int(os.environ.get("DIDA_LAUNCH_INDEX", "0"))
    port = 18000 + 20 * ((int(os.environ["CCS_JOB_ID"]) + offset) % 500)
    print(f"Donau HMPI hosts={hosts} nic={nic} mode={mode}", flush=True)
    # The Dragon head can be on the second host. dstart must address the
    # batch container's socket even when the HMPI parent runs on the first.
    site = {k: v for k, v in os.environ.items()
            if k in ("PATH", "LD_LIBRARY_PATH", "OPAL_PREFIX")
            or k.startswith(("OMPI_MCA_plm", "OMPI_MCA_ras"))
            or (k.startswith(("CCS_", "DONAU_")) and
                not re.search("TOKEN|SECRET|PASS|KEY|CRED|AUTH|ENV|COOKIE", k, re.I))}
    os.environ["DIDA_SITE_MCA"] = json.dumps(site)
    print(f"Site settings={sorted(site)}", flush=True)
    flags = []
    if mode.removesuffix("-ping") in ("ddict", "queue"):
        flags = ["--attachable"]
        os.environ["DRAGON_ATTACH_TOKEN"] = secrets.token_hex(32)

    facts.CONFIG_FILE_PATH = Path.cwd() / "dragon-config.json"
    command = f"bash {root}/distribute.sh {{nnodes}}"
    facts.CONFIG_FILE_PATH.write_text(json.dumps({
        "netconfig_mpiexec_override": command,
        "backend_mpiexec_override": command,
    }, indent=2))
    sys.argv = [
        "dragon", "-m", "-w", "pbs+pals", "-N", "2", "-t", "tcp", "-o", "tcp", *flags,
        "--network-prefix", f"^{re.escape(nic)}$", "--port", str(port),
        "--overlay-port", str(port + 5), "--frontend-port", str(port + 10),
        str(root / "controller.py"), mode, batch, str(Path.cwd()), *hosts,
    ]
    main()
