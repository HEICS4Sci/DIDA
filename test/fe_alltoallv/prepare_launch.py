"""Create a local staging archive from FE's coupled-launcher revision 97744ae."""
import io
from pathlib import Path
import subprocess
import sys
import tarfile


def prepare(repo, output, *, owner_cpus=False):
    base = subprocess.check_output(
        ["git", "-c", "core.autocrlf=false", "archive", "97744ae", "examples/dida_lingsheng"],
        cwd=repo,
    )
    with tarfile.open(fileobj=io.BytesIO(base)) as source, tarfile.open(output, "x") as target:
        for item in source:
            stream = source.extractfile(item) if item.isfile() else None
            if item.name == "examples/dida_lingsheng/app.py":
                data = stream.read()
                # plan_many orders otherwise equal tasks by their random runtime IDs.
                # Reserve 1 MiB less for NN to place DA first in every trial.
                old = b"memory_bytes=mem_per_node_bytes * nn_nodes,"
                if data.count(old) != 1:
                    raise ValueError("Unexpected launcher revision")
                data = data.replace(old, b"memory_bytes=(mem_per_node_bytes - MIB) * nn_nodes,")
                if owner_cpus:
                    # The historical CoupledTask example predates the native owner's CPU option.
                    option = b'    parser.add_argument("--mem-per-node-gib",'
                    backend = b"                pool_bytes=options.pool_mib * MIB,"
                    if data.count(option) != 1 or data.count(backend) != 1:
                        raise ValueError("Unexpected SHM launcher revision")
                    data = data.replace(option, b'    parser.add_argument("--shm-cpus-per-node", type=int, default=0)\n' + option)
                    data = data.replace(
                        option,
                        b'    parser.add_argument("--shm-shared-cpu-ids", '
                        b'type=lambda text: tuple(int(cpu) for cpu in text.split(",")), default=())\n'
                        + option,
                    )
                    data = data.replace(backend, backend + b"\n                per_node_cpus=options.shm_cpus_per_node,")
                    data = data.replace(
                        backend, backend + b"\n                shared_cpu_ids=options.shm_shared_cpu_ids,"
                    )
                stream = io.BytesIO(data)
                item.size = len(data)
            target.addfile(item, stream)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]), owner_cpus="--owner-cpus" in sys.argv[3:])
