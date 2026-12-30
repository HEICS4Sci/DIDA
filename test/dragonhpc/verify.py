"""Check the 100 km FengWu C2 case against a native GTC run (Python 3.11+)."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import sys


TIMES = ("202409120000", "202409120600", "202409121200", "202409121800")
TAGS = (9002, 8002, 8003, 8004)  # initial ensemble, then all but the last cycle
FIELDS = (b"phi", b"q", b"u", b"v", b"pt")
OUTPUT = "letkf_output_nc_to_bin"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def tile_name(kind, rank, time):
    return (f"{kind}field_fengwu_test_e1801_256x128/d_{rank:03d}/"
            f"rank_{rank:08d}_{time}.bin")


def expected(cycles):
    return {tile_name(kind, rank, time)
            for time in TIMES[:cycles] for rank in range(16) for kind in ("amb", "axb")}


def inventory(root):
    return {p.relative_to(root).as_posix() for p in root.rglob("rank_*.bin")}


def load_reference(run, cycles):
    # Archived runs may retain only the digests. Never patch holes in a partial
    # set of actual fields by mixing in a second source.
    names = inventory(run / OUTPUT)
    if names:
        source = OUTPUT
        hashes = {}
        for name in sorted(names & expected(cycles)):
            with (run / OUTPUT / name).open("rb") as stream:
                hashes[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    elif (run / "hashes.json").is_file():
        source = "hashes.json"
        hashes = json.loads((run / source).read_text())
        names = set(hashes)
    else:
        source = "fields.sha256"
        hashes = {}
        for line in (run / source).read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            name = name.removeprefix(OUTPUT + "/")
            require(name not in hashes, f"Duplicate reference path {name}")
            hashes[name] = digest
        names = set(hashes)
    require(names == expected(cycles) or names == expected(4),
            f"Invalid {source} reference for {cycles} cycles ({len(names)} files)")
    return hashes, source, len(names) // 32


def read_tile(root, name, components, hashes):
    # DA/utils/da_output.F90 writes the 136-byte header, then for each
    # variable one increment or three fields (background and two spreads).
    raw = (root / name).read_bytes()
    hashes[name] = hashlib.sha256(raw).hexdigest()
    require(struct.unpack_from("<5i", raw) == (256, 128, 13, 0, 5), f"Grid: {name}")
    require(tuple(raw[i:i + 20].strip() for i in range(20, 120, 20)) == FIELDS,
            f"Variables: {name}")
    box = struct.unpack_from("<4i", raw, 120)
    x0, x1, y0, y1 = box
    require(1 <= x0 <= x1 <= 256 and 1 <= y0 <= y1 <= 128, f"Bounds: {name}")
    count = 13 * (x1 - x0 + 1) * (y1 - y0 + 1)
    require(len(raw) == 136 + 4 * count * components * len(FIELDS), f"Size: {name}")
    data = memoryview(raw)[136:].cast("f")
    require(all(map(math.isfinite, data)), f"NaN or infinity: {name}")
    return box, data, count


def audit_fields(run, cycles):
    root = run / OUTPUT
    names = inventory(root)
    require(names == expected(cycles), f"Missing or extra fields: {sorted(names ^ expected(cycles))[:5]}")
    hashes = {}
    for time in TIMES[:cycles]:
        covered = bytearray(256 * 128)
        for rank in range(16):
            amb, axb = (tile_name(kind, rank, time) for kind in ("amb", "axb"))
            box, inc, n = read_tile(root, amb, 1, hashes)
            other, bg, _ = read_tile(root, axb, 3, hashes)
            require(box == other, f"Mismatched tiles: {amb}")
            x0, x1, y0, y1 = box
            for y in range(y0 - 1, y1):
                for i in range(y * 256 + x0 - 1, y * 256 + x1):
                    require(not covered[i], f"Overlapping tiles: {amb}")
                    covered[i] = 1
            for j in range(len(FIELDS)):
                offset = 3 * j * n
                require(min(bg[offset + n:offset + 3 * n]) >= 0, f"Negative spread: {axb}")
                # Reject overflow in the analysis reconstructed from finite
                # FP32 background and increment fields.
                analysis = map(float.__add__, bg[offset:offset + n], inc[j * n:(j + 1) * n])
                require(max(map(abs, analysis)) <= 3.4028234663852886e38, f"Overflow: {amb}")
        require(all(covered), f"Incomplete grid: {time}")
    return hashes


def checksums(run, cycles):
    records = {}
    for role, event in (("da", "da_recv"), ("nn", "nn_send")):
        for rank in range(16):
            path = run / "ranklogs" / f"rank_{role}_{rank}.log"
            if not path.is_file():
                continue
            for line in path.read_text(errors="replace").splitlines():
                if f"CHK {event} " not in line:
                    continue
                row = re.search(r"rk=\s*(\d+)\s+tag=\s*(\d+)\s+(.*?)\s+sum=\s*(\S+)", line)
                require(row and int(row[1]) == rank, f"Malformed CHK in {path}: {line}")
                tag = int(row[2])
                require(tag in TAGS[:cycles], f"Unexpected tag {tag} in {path}")
                if role == "nn":
                    require(re.fullmatch(rf"mem_st=\s*{rank + 1}\s+nmem=\s*1", row[3]),
                            f"Wrong ensemble member: {line}")
                key = role, rank, tag
                value = float(row[4])
                require(math.isfinite(value) and key not in records, f"Invalid CHK: {line}")
                records[key] = value
    require(not records or len(records) == 32 * cycles,
            f"Incomplete CHK in {run}: {len(records)}/{32 * cycles}")
    return records


def verify(ref, run, cycles, report):
    require(sys.byteorder == "little", "This case requires a little-endian host")
    require(ref.resolve() != run.resolve(), "Reference and candidate must be different")
    old, source, ref_cycles = load_reference(ref, cycles)
    current = audit_fields(run, cycles)
    (run / "hashes.json").write_text(json.dumps(current, sort_keys=True, indent=2) + "\n")
    diff = sorted(k for k in current if old[k] != current[k])
    report.update(reference_source=source, reference_cycles=ref_cycles,
                  times=TIMES[:cycles], files=len(current), matched=len(current) - len(diff),
                  mismatched_files=diff, finite_fp32=cycles * 256 * 128 * 13 * 5 * 4)
    before = checksums(ref, ref_cycles)
    after = checksums(run, cycles)
    report["checksums"] = {"reference": len(before), "candidate": len(after),
                           "compared": 0, "status": "not verified (CHK unavailable)"}
    if before and after:
        changed = [key for key in after if before[key] != after[key]]
        report["checksums"].update(compared=len(after), mismatches=changed,
                                   status="failed" if changed else "passed")
        require(not changed, f"Rank CHK mismatch: {changed[:5]}")
    require(not diff, f"Field digest mismatch: {diff[:5]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--cycles", type=int, choices=(2, 4), required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.candidate / "numeric.json"
    report = dict(reference=str(args.reference.resolve()), candidate=str(args.candidate.resolve()),
                  cycles=args.cycles, status="failed")
    try:
        verify(args.reference, args.candidate, args.cycles, report)
        report["status"] = "passed"
    except (OSError, ValueError, struct.error) as exc:
        report["error"] = str(exc)
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if report["status"] != "passed":
        raise SystemExit(report["error"])
    print(f"NUMERIC_OK matched={report['matched']}/{report['files']} "
          f"finite_fp32={report['finite_fp32']} CHK={report['checksums']['compared']} "
          f"({report['checksums']['status']})")


if __name__ == "__main__":
    main()
