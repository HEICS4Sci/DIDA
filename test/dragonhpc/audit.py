"""Audit placement and completion of the four-cycle 100 km Dragon job."""

import argparse
import json
from pathlib import Path
import re


def require(condition, message):
    if not condition:
        raise ValueError(message)


def one_line(log, prefix, where):
    lines = [line.strip() for line in log.splitlines() if line.strip().startswith(prefix)]
    require(len(lines) == 1, f"{where}: expected one {prefix}, found {len(lines)}")
    return lines[0]


def audit_rank(path, mode, side, rank, host):
    log = path.read_text(errors="replace")
    role = ("da", "nn")[side]
    size = 32 if mode == "gtc" else 16
    mask = f"{38 * rank}-{38 * rank + 19}"
    header = one_line(log, "role=", path.name)
    require(header == f"role={role} rank={rank} host={host} expected={host} "
            f"mask={mask} numa={rank} size={size}", f"{path.name}: bad placement {header}")
    require("[dragon-error]" not in log, f"{path.name}: Dragon client error")
    # The DIDA master prints this for each MPI world. Non-master ranks exec
    # dida.exe directly, so their exit status is covered by mpirun's return.
    master = rank == 0 and (side == 0 or mode != "gtc")
    require(log.count("END: DIDA Program") == int(master), f"{path.name}: unexpected master completion")
    result = dict(role=role, rank=rank, host=host, mask=mask, numa=rank, size=size)
    if mode == "gtc":
        require("[dragon-open]" not in log and "[dragon-close]" not in log,
                f"{path.name}: Dragon transport active in GTC mode")
        return result

    opened = one_line(log, "[dragon-open]", path.name)
    require(re.fullmatch(rf"\[dragon-open\] role={side} rank={rank} mode={mode} external=[01]", opened),
            f"{path.name}: unexpected open {opened}")
    finish = one_line(log, "[dragon] finish", path.name)
    require(finish == f"[dragon] finish role={role} rank={rank} events=8 pairs=128",
            f"{path.name}: incomplete exchanges {finish}")
    # Four fields in each direction, 16 peers, 64 x 32 x 69 FP32 per pair.
    # The two rank-zero clients also exchange one 4-by-16 int32 layout each.
    messages = 4 * 16 + int(rank == 0)
    nbytes = 4 * 16 * 64 * 32 * 69 * 4 + (4 * 16 * 4 if rank == 0 else 0)
    puts = gets = messages
    sent = received = nbytes
    if (path.parent.parent / "sweep-order").is_file():
        # 3 trials per active width. NN root sends 15 readiness words
        # and one final acknowledgement to DA root.
        extra = 3 * sum(k for k in (1, 2, 4, 8, 16) if rank < k)
        ready = 16 * int(rank == 0)
        puts += extra + side * ready
        gets += extra + (1-side) * ready
        sent += extra * 565248 + 4 * side * ready
        received += extra * 565248 + 4 * (1-side) * ready
    closed = one_line(log, "[dragon-close]", path.name)
    require(closed == f"[dragon-close] role={side} rank={rank} puts={puts} gets={gets} "
            f"sent={sent} received={received} pending=0", f"{path.name}: unexpected totals {closed}")
    result.update(puts=puts, gets=gets, sent=sent, received=received, pending=0)
    return result


def audit(run, mode):
    hosts = (run / "nodes").read_text().split()
    require(len(set(hosts)) == len(hosts) == 2, f"Expected two hosts, got {hosts}")
    controller = (run / "dragon.log").read_text(errors="replace")
    require(one_line(controller, "DIDA_DRAGON_OK", "dragon.log") ==
            f"DIDA_DRAGON_OK mode={mode} hosts={hosts}", "Wrong mode or hosts")
    tasks = ("gtc",) if mode == "gtc" else ("da", "nn")
    for task in tasks:
        require(one_line(controller, f"DRAGON_END role={task} ", "dragon.log") ==
                f"DRAGON_END role={task} rc=0", f"Failed Dragon task {task}")
        require((run / f"{task}.rc").read_text().strip() == "0", f"Failed mpirun {task}")
    if (run / "exit-code").exists():
        require((run / "exit-code").read_text().strip() == "0", "Nonzero job script exit")

    folder = run / "ranklogs"
    files = {f"rank_{role}_{rank}.log" for role in ("da", "nn") for rank in range(16)}
    require({p.name for p in folder.glob("rank_*.log")} == files, "Expected DA/NN rank logs 0..15")
    rows = [audit_rank(folder / f"rank_{role}_{rank}.log", mode, side, rank, hosts[side])
            for side, role in enumerate(("da", "nn")) for rank in range(16)]
    report = dict(mode=mode, hosts=hosts, ranks=len(rows), tasks=tasks, placement=rows)
    if mode != "gtc":
        report["totals"] = {key: sum(row[key] for row in rows)
                            for key in ("puts", "gets", "sent", "received", "pending")}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("mode", choices=("gtc", "ddict", "queue"))
    args = parser.parse_args()
    output = args.run / "audit.json"
    try:
        report = audit(args.run, args.mode)
    except (OSError, ValueError) as exc:
        output.write_text(json.dumps(dict(mode=args.mode, status="failed", error=str(exc))) + "\n")
        raise SystemExit(str(exc))
    report["status"] = "passed"
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"DRAGON_AUDIT_OK mode={args.mode} ranks={report['ranks']} hosts={report['hosts']}",
          report.get("totals", ""))


if __name__ == "__main__":
    main()
