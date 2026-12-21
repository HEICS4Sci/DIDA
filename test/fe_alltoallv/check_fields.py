"""Independent output and payload audit. Does not grant performance eligibility."""
import hashlib
import json
import os
from pathlib import Path
import sys

from verify import require, verify


def manifest(root):
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*.bin")) if p.is_file()}


def main(root, reference):
    job = os.environ["CCS_JOB_ID"]
    baseline = manifest(reference)
    require(len(baseline) == 64, "Expected the two-cycle native GTC reference")
    out = {"job": job, "reference": str(reference), "baseline": baseline, "products": {}, "events": {}}
    for name in ("direct", "gtc3", "a2a"):
        arm = root / name
        require((arm / "rc").read_text().strip() == "0", f"{name} launch failed")
        cleanup = json.loads((arm / "fe-diagnostics.json").read_text())["cleanup"]
        require(cleanup["ok"] and not cleanup["residual"] and not cleanup["errors"],
                f"{name} FE cleanup failed")
        data = manifest(arm / "letkf_output_nc_to_bin")
        require(data == baseline, f"{name} output differs from native GTC")
        out["products"][name] = data
        out["events"][name] = verify(root, name)
        require([e["digest"] for e in out["events"][name]] ==
                [e["digest"] for e in out["events"]["direct"]], f"Field mismatch in {name}")
        print(name, "4 exchanges, 1024 verified slices, 64 files, clean shutdown")
    path = root / f"fields-{job}.json"
    with path.open("x") as stream:
        json.dump(out, stream, indent=2)
    print("FIELD_AUDIT_OK", path)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
