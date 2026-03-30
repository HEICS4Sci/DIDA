#!/usr/bin/env bash
# tree_duplication.sh — 在源文件目录下构建 tree/<stem>/{0..X-1}/ 并复制文件，校验 md5
# 用法: tree_duplication.sh <源文件路径> <复制份数X>

set -euo pipefail

usage() {
  echo "usage: $0 <source_file> <copies>" >&2
  echo "  copies: positive integer (subdirs 0 .. copies-1)" >&2
}

log() {
  echo "[tree_duplication] $*"
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  usage
  exit 0
fi

if [[ $# -ne 2 ]]; then
  usage
  exit 1
fi

SRC="$1"
X="$2"

if [[ ! -f "$SRC" ]]; then
  echo "error: source is not a regular file: $SRC" >&2
  exit 1
fi

if ! [[ "$X" =~ ^[1-9][0-9]*$ ]]; then
  echo "error: copies must be a positive integer, got: $X" >&2
  exit 1
fi

SRC_DIR="$(cd "$(dirname -- "$SRC")" && pwd)"
SRC_BASE="$(basename -- "$SRC")"
# 不含后缀的“主名”；无点则整名为 stem
STEM="${SRC_BASE%.*}"
if [[ "$STEM" == "$SRC_BASE" ]]; then
  STEM="$SRC_BASE"
fi

TREE_ROOT="${SRC_DIR}/tree"
STEM_DIR="${TREE_ROOT}/${STEM}"

log "source: ${SRC_DIR}/${SRC_BASE}"
log "tree root: ${TREE_ROOT}"
log "stem folder: ${STEM_DIR}"
log "subdirs: 0 .. $((X - 1))"

mkdir -p "$STEM_DIR"

for ((i = 0; i < X; i++)); do
  sub="${STEM_DIR}/${i}"
  mkdir -p "$sub"
  cp -a -- "${SRC_DIR}/${SRC_BASE}" "${sub}/${SRC_BASE}"
  log "copied -> ${sub}/${SRC_BASE}"
done

log "verifying md5sum..."
SUM_SRC="$(md5sum -- "${SRC_DIR}/${SRC_BASE}" | awk '{print $1}')"
log "source md5: ${SUM_SRC}"

fail=0
for ((i = 0; i < X; i++)); do
  dst="${STEM_DIR}/${i}/${SRC_BASE}"
  sum_dst="$(md5sum -- "$dst" | awk '{print $1}')"
  if [[ "$sum_dst" != "$SUM_SRC" ]]; then
    echo "error: md5 mismatch: ${dst}" >&2
    echo "  expected ${SUM_SRC}  got ${sum_dst}" >&2
    fail=1
  else
    log "ok: ${dst}"
  fi
done

if [[ "$fail" -ne 0 ]]; then
  echo "error: verification failed (see above)" >&2
  exit 1
fi

log "all ${X} copy/copies match source md5."
exit 0
