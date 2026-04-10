#!/usr/bin/env bash
# obs_duplication.sh — 对写死的观测文件列表依次调用 tree_duplication.sh
# 用法: ./obs_duplication.sh
# 依赖: 与本脚本同目录的 tree_duplication.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TREE_DUP="${SCRIPT_DIR}/tree_duplication.sh"

OBS_BIN="/home/thdida_group/thdida/data/share_data/jiaqilong/bin"
COPIES=4

# 写死的文件名（位于 OBS_BIN 下）
OBS_FILES=(
  "2018-01-01-00_00_00.bin"
  "2018-01-01-06_00_00.bin"
  "2018-01-01-12_00_00.bin"
  "2018-01-01-18_00_00.bin"
  "2018-01-02-00_00_00.bin"
  "2018-01-02-06_00_00.bin"
  "2018-01-02-12_00_00.bin"
  "2018-01-02-18_00_00.bin"
)

log() {
  echo "[obs_duplication] $*"
}

if [[ ! -f "$TREE_DUP" ]]; then
  echo "error: tree_duplication.sh not found: $TREE_DUP" >&2
  exit 1
fi

if [[ ! -d "$OBS_BIN" ]]; then
  echo "error: directory not found: $OBS_BIN" >&2
  exit 1
fi

log "dir=$OBS_BIN  copies=$COPIES  files=${#OBS_FILES[@]}"

for name in "${OBS_FILES[@]}"; do
  f="${OBS_BIN}/${name}"
  if [[ ! -f "$f" ]]; then
    echo "error: missing file: $f" >&2
    exit 1
  fi
  log "---- ${name} ----"
  bash "$TREE_DUP" "$f" "$COPIES"
done

log "done."
