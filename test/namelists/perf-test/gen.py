#!/usr/bin/env python3
"""
Generate perf-test namelist files from 16.input template.

Usage:
    python gen.py                          # generate default set in current dir
    python gen.py --outdir s312            # generate default set into s312/
    python gen.py --config s312            # use named config set
    python gen.py --config s312 200 300    # only specific ensemble counts
    python gen.py --config w --outdir w    # weak scaling w (500~10250)
    python gen.py --config strong-s312-5300  # strong: ens=5300, LETKF from s312 200~5300
"""
import os
import sys
import argparse

TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "16.input")

CONFIG_SETS = {
    "s210": [
        # (ensemble, letkf_procs, px, py)
        (200,   3360,   80,  42),
        (300,   5040,  120,  42),
        (500,   8400,  120,  70),
        (850,  14240,  160,  89),
        (1400, 23520,  240,  98),
        (2200, 36864,  288, 128),
        (3650, 61200,  360, 170),
        (5300, 89280,  720, 124),
        (7700, 129600, 720, 180),
        (10250, 172080, 720, 239),
    ],
    "s312": [
        (200,   4992,   96,  52),
        (300,   7440,  120,  62),
        (500,  12480,  160,  78),
        (850,  21120,  240,  88),
        (1400, 34848,  288, 121),
        (2200, 54720,  360, 152),
        (3650, 91200,  480, 190),
        (5300, 132480, 720, 184),
        (7700, 192240, 720, 267),
        (10250, 255600, 720, 355),
    ],
    "s397": [
        (200,    6144,   96,  64),
        (300,    9360,  120,  78),
        (500,   15360,  160,  96),
        (850,   25920,  240, 108),
        (1400,  43200,  360, 120),
        (2200,  68160,  480, 142),
        (3650, 113280,  480, 236),
        (5300, 164160,  720, 228),
        (7700, 238320,  720, 331),
        (10250, 316800, 720, 440),
    ],
    # w-*：弱扩展（集合/LETKF/px/py 与资源表一致）
    "w": [
        (500,    4992,   96,  52),
        (850,    7440,  120,  62),
        (1400,  12480,  160,  78),
        (2200,  21120,  240,  88),
        (3650,  34848,  288, 121),
        (5300,  54720,  360, 152),
        (7700,  91200,  480, 190),
        (10250, 132480, 720, 184),
    ],
    "s264": [
        (200,   4224,   96,  44),
        (300,   6336,  144,  44),
        (500,  10560,  160,  66),
        (850,  18000,  180, 100),
        (1400, 29664,  288, 103),
        (2200, 46368,  288, 161),
        (3650, 77040,  720, 107),
        (5300, 111840, 480, 233),
        (7700, 162720, 720, 226),
        (10250, 216720, 720, 301),
    ],
    "strong-s264-2200": [
        # Strong scaling: fixed ensemble=2200, LETKF procs from s264 ens 200~2200
        (2200,  4224,   96,  44),
        (2200,  6336,  144,  44),
        (2200, 10560,  160,  66),
        (2200, 18000,  180, 100),
        (2200, 29664,  288, 103),
        (2200, 46368,  288, 161),
    ],
    "strong-s264-3650": [
        # Strong scaling: fixed ensemble=3650, LETKF procs = s264 weak rows (200~3650)
        (3650,  4224,   96,  44),
        (3650,  6336,  144,  44),
        (3650, 10560,  160,  66),
        (3650, 18000,  180, 100),
        (3650, 29664,  288, 103),
        (3650, 46368,  288, 161),
        (3650, 77040,  720, 107),
    ],
    "strong-s264-5300": [
        # Strong scaling: fixed ensemble=5300, LETKF procs = s264 weak rows (200~5300)
        (5300,  4224,   96,  44),
        (5300,  6336,  144,  44),
        (5300, 10560,  160,  66),
        (5300, 18000,  180, 100),
        (5300, 29664,  288, 103),
        (5300, 46368,  288, 161),
        (5300, 77040,  720, 107),
        (5300, 111840, 480, 233),
    ],
    "strong-s312-5300": [
        # Strong scaling: fixed ensemble=5300, LETKF/px/py = s312 weak rows (200~5300)
        (5300,   4992,   96,  52),
        (5300,   7440,  120,  62),
        (5300,  12480,  160,  78),
        (5300,  21120,  240,  88),
        (5300,  34848,  288, 121),
        (5300,  54720,  360, 152),
        (5300,  91200,  480, 190),
        (5300, 132480,  720, 184),
    ],
    "strong-s312-2200": [
        # Strong scaling: fixed ensemble=2200, LETKF/px/py = s312 weak rows (200~5300)
        (2200,   4992,   96,  52),
        (2200,   7440,  120,  62),
        (2200,  12480,  160,  78),
        (2200,  21120,  240,  88),
        (2200,  34848,  288, 121),
        (2200,  54720,  360, 152),
        (2200,  91200,  480, 190),
        (2200, 132480,  720, 184),
    ],
    "strong-s312-2200-io-obs": [
        # Strong scaling io-obs: fixed ensemble=2200, LETKF/px/py = s312 weak rows (200~5300)
        (2200,   4992,   96,  52),
        (2200,   7440,  120,  62),
        (2200,  12480,  160,  78),
        (2200,  21120,  240,  88),
        (2200,  34848,  288, 121),
        (2200,  54720,  360, 152),
        (2200,  91200,  480, 190),
        (2200, 132480,  720, 184),
    ],
}

DEFAULT_CONFIG = "s210"

NUM_FILES = 153
MAX_ACTIVE = 50


def make_perlin_counts(ens):
    base = ens // MAX_ACTIVE
    remainder = ens % MAX_ACTIVE
    counts = [base] * MAX_ACTIVE + [0] * (NUM_FILES - MAX_ACTIVE)
    for i in range(remainder):
        counts[i] += 1
    return counts


def format_perlin_line(counts):
    """Compact Fortran repeat notation: 4*5, 3*4, 103*0"""
    parts = []
    i = 0
    while i < len(counts):
        val = counts[i]
        run = 1
        while i + run < len(counts) and counts[i + run] == val:
            run += 1
        if run > 1:
            parts.append(f"{run}*{val}")
        else:
            parts.append(str(val))
        i += run
    return "    perlin_member_counts = " + ", ".join(parts)


def generate(ens, letkf_procs, px, py, template_lines):
    lines = list(template_lines)
    for idx, line in enumerate(lines):
        stripped = line.strip()

        if stripped.startswith("atm_ensemble_total"):
            lines[idx] = f"    atm_ensemble_total = {ens}\n"
        elif stripped.startswith("svr_ensemble"):
            lines[idx] = f"    svr_ensemble = {ens}\n"
        elif stripped.startswith("member_total"):
            lines[idx] = f"    member_total = {ens}\n"
        elif stripped.startswith("atm_stride"):
            lines[idx] = f"    atm_stride = {letkf_procs}\n"
        elif stripped.startswith("da_group") and not stripped.startswith("da_group_num"):
            lines[idx] = f"    da_group = {letkf_procs}\n"
        elif stripped.startswith("da_stride"):
            lines[idx] = f"    da_stride = {letkf_procs}\n"
        elif stripped.startswith("da_px"):
            lines[idx] = f"    da_px = {px} ! 经度\n"
        elif stripped.startswith("da_py"):
            lines[idx] = f"    da_py = {py} ! 纬度\n"
        elif stripped.startswith("perlin_member_counts"):
            counts = make_perlin_counts(ens)
            lines[idx] = format_perlin_line(counts) + "\n"

    return lines


def main():
    parser = argparse.ArgumentParser(description="Generate perf-test namelists")
    parser.add_argument("--config", default=DEFAULT_CONFIG,
                        choices=CONFIG_SETS.keys(),
                        help="Config set name (default: %(default)s)")
    parser.add_argument("--outdir", default=None,
                        help="Output directory (default: same as --config)")
    parser.add_argument("ensembles", nargs="*", type=int,
                        help="Only generate these ensemble counts")
    args = parser.parse_args()

    configs = CONFIG_SETS[args.config]
    outdir = args.outdir or args.config
    script_dir = os.path.dirname(os.path.abspath(__file__))
    out_path_base = os.path.join(script_dir, outdir)
    os.makedirs(out_path_base, exist_ok=True)

    if args.config == "strong-s264-3650":
        template_path = os.path.join(script_dir, "s264", "3650.input")
    elif args.config == "strong-s264-5300":
        template_path = os.path.join(script_dir, "s264", "5300.input")
    elif args.config == "strong-s312-5300":
        template_path = os.path.join(script_dir, "s312", "5300.input")
    elif args.config == "strong-s312-2200":
        template_path = os.path.join(script_dir, "strong-s312-5300", "l132480.input")
    elif args.config == "strong-s312-2200-io-obs":
        template_path = os.path.join(script_dir, "strong-s312-5300-io-obs", "l132480.input")
    else:
        template_path = TEMPLATE
    with open(template_path, "r") as f:
        template_lines = f.readlines()

    filter_ens = set(args.ensembles) if args.ensembles else None

    all_ens = set(c[0] for c in configs)
    strong_scaling = len(all_ens) == 1 and len(configs) > 1

    for ens, letkf_procs, px, py in configs:
        if filter_ens and ens not in filter_ens:
            continue
        out_lines = generate(ens, letkf_procs, px, py, template_lines)
        fname = f"l{letkf_procs}.input" if strong_scaling else f"{ens}.input"
        out_path = os.path.join(out_path_base, fname)
        with open(out_path, "w") as f:
            f.writelines(out_lines)
        counts = make_perlin_counts(ens)
        assert sum(counts) == ens, f"perlin sum mismatch: {sum(counts)} != {ens}"
        print(f"  {out_path}  ens={ens}  letkf={letkf_procs}  px={px}  py={py}  "
              f"total_proc={letkf_procs+ens}  perlin_sum={sum(counts)}")

    print("Done.")


if __name__ == "__main__":
    main()
