#!/usr/bin/env python3
"""仅补全 module_coupler_config.F90 中下列 namelist 项（若缺失则追加，使用模块默认值）：
  da_px, da_py, da_proc_partition（约 121–126 行）
  cfengwu_data_duplication（约 108 行）
  decouple_enabled（约 138 行）
  da_skip_obs_num_comm, da_obs_comm_ngroup（约 142–144 行）
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

# 顺序与 Fortran 中相对位置一致（仅含本脚本负责的变量）
NAMELIST_ORDER = [
    "da_px",
    "da_py",
    "da_proc_partition",
    "cfengwu_data_duplication",
    "decouple_enabled",
    "da_skip_obs_num_comm",
    "da_obs_comm_ngroup",
]

DEFAULTS: dict[str, str] = {
    "da_px": "0",
    "da_py": "0",
    "da_proc_partition": "'lon_contiguous'",
    "cfengwu_data_duplication": "1",
    "decouple_enabled": ".false.",
    "da_skip_obs_num_comm": ".true.",
    "da_obs_comm_ngroup": "1",
}


def names_in_namelist_block(block: str) -> set[str]:
    return set(re.findall(r"^\s*([a-zA-Z_][a-zA-Z0-9_]*)\s*=", block, re.MULTILINE))


def patch_file(path: Path) -> bool:
    text = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"^(&namelist_total\s*\n)(.*?)(^/\s*$)", text, re.MULTILINE | re.DOTALL)
    if not m:
        print(f"skip (no &namelist_total): {path}", file=sys.stderr)
        return False

    prefix, block, suffix = m.group(1), m.group(2), m.group(3)
    present = names_in_namelist_block(block)
    missing = [v for v in NAMELIST_ORDER if v not in present]
    if not missing:
        return False

    insert_lines = [f"    {v} = {DEFAULTS[v]}\n" for v in missing]
    new_block = block.rstrip("\n") + "\n" + "".join(insert_lines)
    new_text = text[: m.start()] + prefix + new_block + suffix + text[m.end() :]
    path.write_text(new_text, encoding="utf-8")
    return True


def strip_removed_keys(path: Path) -> bool:
    """移除此前批量补全时加入的 svr_proc_num 行（仅匹配曾写入的取值）。"""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines(keepends=True)

    def drop_line(ln: str) -> bool:
        return ln.strip() == "svr_proc_num = 0"

    new_lines = [ln for ln in lines if not drop_line(ln)]
    if new_lines == lines:
        return False
    path.write_text("".join(new_lines), encoding="utf-8")
    return True


def main() -> None:
    root = Path(__file__).resolve().parent
    inputs = sorted(root.rglob("*.input"))
    stripped = patched = 0
    for p in inputs:
        if strip_removed_keys(p):
            stripped += 1
        if patch_file(p):
            patched += 1
    print(f"stripped old keys in {stripped} file(s), patched {patched} file(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
