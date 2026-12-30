"""Configure the installed two-mode FE example for 16 ranks per host."""
from functools import partial
from pathlib import Path
import sys
from types import SimpleNamespace

driver = Path.home() / "DIDA-master/pr6-numa-1229a/p3site2"
sys.path.insert(0, str(driver))
import coupled

# The example constructs one MPIConfig for the whole 32-rank MPMD task.
# Its packed default could put more than 16 ranks on one host at 20 threads.
coupled.task_backends = SimpleNamespace(
    MPIConfig=partial(coupled.task_backends.MPIConfig, rank_placement="uniform")
)
if __name__ == "__main__":
    raise SystemExit(coupled.main())
