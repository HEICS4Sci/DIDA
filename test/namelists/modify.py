#!/usr/bin/env python3
import argparse
import datetime
import os
import sys
from typing import List, Optional, Tuple


def parse_time_value(raw_value: str) -> datetime.datetime:
    parts = [int(part.strip()) for part in raw_value.split(",") if part.strip()]
    return datetime.datetime(*parts)


def parse_int_value(raw_value: str) -> int:
    return int(raw_value.strip())


def format_time_value(value: datetime.datetime) -> str:
    return f"{value.year}, {value.month}, {value.day}, {value.hour}, {value.minute}"


def extract_key_value(line: str) -> Optional[Tuple[str, str]]:
    if "=" not in line:
        return None
    key, value = line.split("=", 1)
    return key.strip(), value.strip()


def update_line(line: str, key: str, new_value: str) -> str:
    prefix, _ = line.split("=", 1)
    return f"{prefix.rstrip()} = {new_value}"


def modify_namelist(
    lines: List[str],
    num_cycles: Optional[int],
    num_members: Optional[int],
    num_letkf_procs: Optional[int],
    comm_middleware: Optional[str] = None,
) -> Tuple[List[str], List[Tuple[str, str]]]:
    in_total = False
    da_start_time = None
    da_in_seconds = None

    for raw_line in lines:
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("&"):
            in_total = line[1:].strip() == "namelist_total"
            continue
        if line.startswith("/"):
            in_total = False
            continue
        if not in_total:
            continue
        parsed = extract_key_value(raw_line)
        if not parsed:
            continue
        key, value = parsed
        if key == "da_start_time":
            da_start_time = parse_time_value(value)
        elif key == "da_in_seconds":
            da_in_seconds = parse_int_value(value)

    if num_cycles is not None:
        if da_start_time is None or da_in_seconds is None:
            raise ValueError("Missing da_start_time or da_in_seconds in namelist_total.")
        end_time = da_start_time + datetime.timedelta(seconds=num_cycles * da_in_seconds)
        end_time_value = format_time_value(end_time)
    else:
        end_time_value = None

    updated_lines = []
    modified_pairs = []
    in_total = False
    for raw_line in lines:
        line = raw_line.strip()
        if not line:
            updated_lines.append(raw_line)
            continue
        if line.startswith("&"):
            in_total = line[1:].strip() == "namelist_total"
            updated_lines.append(raw_line)
            continue
        if line.startswith("/"):
            in_total = False
            updated_lines.append(raw_line)
            continue

        if in_total:
            parsed = extract_key_value(raw_line)
            if parsed:
                key, _ = parsed
                if key == "end_time" and end_time_value is not None:
                    new_line = update_line(raw_line, key, end_time_value)
                    updated_lines.append(new_line)
                    modified_pairs.append((raw_line, new_line))
                    continue
                if key in {"atm_ensemble_total", "svr_ensemble"} and num_members is not None:
                    new_line = update_line(raw_line, key, str(num_members))
                    updated_lines.append(new_line)
                    modified_pairs.append((raw_line, new_line))
                    continue
                if key in {"atm_stride", "da_group", "da_stride"} and num_letkf_procs is not None:
                    new_line = update_line(raw_line, key, str(num_letkf_procs))
                    updated_lines.append(new_line)
                    modified_pairs.append((raw_line, new_line))
                    continue
                if key == "comm_middleware" and comm_middleware is not None:
                    new_line = update_line(raw_line, key, f"'{comm_middleware}'")
                    updated_lines.append(new_line)
                    modified_pairs.append((raw_line, new_line))
                    continue

        updated_lines.append(raw_line)

    return updated_lines, modified_pairs


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Modify namelist values based on optional parameters.",
        epilog=(
            "Example:\n"
            "  python3 modify_namelist.py namelists/kp.input "
            "namelists/c1-m16-l128.input "
            "--num_cycles 1 --num_members 16 --num_letkf_procs 128"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("reference_namelist", help="Reference namelist input path.")
    parser.add_argument(
        "modified_namelist",
        nargs="?",
        default=None,
        help="Modified namelist output path (optional).",
    )
    parser.add_argument("--num_cycles", type=int, default=None)
    parser.add_argument("--num_members", type=int, default=None)
    parser.add_argument("--num_letkf_procs", type=int, default=None)
    parser.add_argument("--comm", type=str, default=None)

    args = parser.parse_args()

    with open(args.reference_namelist, "r") as handle:
        lines = handle.read().splitlines()

    updated_lines, modified_pairs = modify_namelist(
        lines,
        num_cycles=args.num_cycles,
        num_members=args.num_members,
        num_letkf_procs=args.num_letkf_procs,
        comm_middleware=args.comm,
    )
    output = "\n".join(updated_lines) + "\n"

    if args.modified_namelist:
        output_dir = os.path.dirname(args.modified_namelist)
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
        with open(args.modified_namelist, "w") as handle:
            handle.write(output)
        sys.stdout.write("Output namelist to {}\n".format(args.modified_namelist))
    else:
        sys.stdout.write(output)

    if modified_pairs:
        sys.stdout.write("======== modified lines ========\n")
        for old_line, new_line in modified_pairs:
            sys.stdout.write("{}\n".format(new_line))
        sys.stdout.write("================\n")
    else:
        sys.stdout.write("NO modification applied, just copy the namelist\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
