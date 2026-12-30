#!/bin/bash
# One-node post-build smoke. Run on a fresh, small Donau allocation.
set -eo pipefail
source "$HOME/DIDA-master/kp.sourceme"
set -u
umask 077
root=$(cd "$(dirname "$0")/../.." && pwd -P)
sdk=$root/slots-$1/.runs/fe-release
modules=$HOME/DIDA-master/gtc-ls2-1228a/cpu-1228b/DIDA/build
python=$HOME/fusionengine-gate-venv/bin/python
export PYTHONPATH=$root/FusionEngine/src:$root/FusionEngine
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir "$root/smoke-$CCS_JOB_ID"
cd "$root/smoke-$CCS_JOB_ID"
mpifort -fopenmp -ffree-line-length-none -fallow-argument-mismatch -fPIC -DDIDA_KP \
    -DDA_COUPLING=1 -DDIDA_USE_PNETCDF -DLOG_MINFO=1 -DLON_SLICE=1 -DWITH_FE_SDK \
    -I"$sdk/include" -I"$modules" -I"$modules/COUPLER" \
    -c "$root/COUPLER/src/module_fe_coupler.F90" -o coupler.o
echo FORTRAN_COUPLER_OK
"$python" -B - <<'PY'
import asyncio
import os
from pathlib import Path
from fusionengine import Engine, EngineConfig, SharedMemoryConfig
from fusionengine.executors.node_service import _interface_ipv4
from fusionengine.errors import BackendError

cpus = sorted(os.sched_getaffinity(0))[:6]
assert len(cpus)==6
os.sched_setaffinity(0, cpus)
try:
    _interface_ipv4("fe_missing_0")
except BackendError:
    print("NO_FALLBACK_OK", flush=True)
else:
    raise AssertionError("unexpected interface fallback")

async def check(dev, shared):
    cfg = SharedMemoryConfig(per_node_cpus=0 if shared else 2,
                             shared_cpu_ids=tuple(cpus[:2]) if shared else (),
                             network_interface=dev, pool_bytes=16*1024**2)
    engine = await Engine.create(EngineConfig(data_backend=cfg, work_dir=Path.cwd()/dev))
    try:
        info = engine._data_service.connection_info()
        owner, = info.parameters["nodes"]
        assert owner["host"]==_interface_ipv4(dev)
        proc=engine._processes.groups["data-service"].processes["shm-owner-0"]
        mask=os.sched_getaffinity(proc.pid)
        assert len(mask)==2 and mask.issubset(cpus)
        if shared: assert mask==set(cpus[:2])
        for t in Path(f"/proc/{proc.pid}/task").iterdir():
            assert os.sched_getaffinity(int(t.name))==mask
        print("ENGINE_OWNER_OK", dev, "shared" if shared else "dedicated", sorted(mask), flush=True)
    finally:
        report=await engine.shutdown()
        assert report.ok, report

async def main():
    await check("enp26s0f0", False)
    await check("roh1", True)

asyncio.run(main())
PY
echo INTEGRATION_OK
