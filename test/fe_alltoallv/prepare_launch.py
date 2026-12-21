"""Create a local staging archive from FE's coupled-launcher revision 97744ae."""
import io
from pathlib import Path
import subprocess
import sys
import tarfile


def prepare(repo, output):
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
                stream = io.BytesIO(data)
                item.size = len(data)
            target.addfile(item, stream)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
