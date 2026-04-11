#!/usr/bin/env bash
# 仅接收一个参数：复制份数 N（生成 .1 .. .N，与 cfengwu_data_duplication 分段后缀一致）。
# 在 ${SCRIPT_DIR}/exptest/fengwu-lite/configs 下校验 25km + 100km 所需文件；复制真实文件后，
# 25km 的 weights_128x256_22.bin.N 为指向 weights_1440x721.bin.N 的软链接（与无后缀时一致）。

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CFG="${SCRIPT_DIR}/exptest/fengwu-lite/configs"
N="${1:-}"

W25_LINK_NAME="weights_128x256_22.bin"
W25_REAL_NAME="weights_1440x721.bin"

usage() {
  echo "usage: $0 <copies>" >&2
  echo "  copies: positive integer, number of suffixed backups (.1 .. .N)" >&2
}

if [[ -z "${N}" ]]; then
  usage
  exit 1
fi

if ! [[ "${N}" =~ ^[1-9][0-9]*$ ]]; then
  echo "error: copies must be a positive integer, got: ${N}" >&2
  exit 1
fi

# 需物理存在的文件（25km 用 weights_1440x721.bin，不再把 weights_128x256_22.bin 当作复制对象）
REQUIRED_FILES=(
  # 25km
  "model_1440x721.yaml"
  "${W25_REAL_NAME}"
  "fengwu_mean.npy"
  "fengwu_std.npy"
  # 100km
  "model_128x256.yaml"
  "weights_128x256.bin"
  "fengwu_mean_128x256.npy"
  "fengwu_std_128x256.npy"
)

missing=()
for base in "${REQUIRED_FILES[@]}"; do
  f="${CFG}/${base}"
  if [[ ! -e "${f}" ]]; then
    missing+=("${f}")
  fi
done

# 25km namelist 中 checkpoint 名为 weights_128x256_22.bin，应为指向 weights_1440x721.bin 的软链
w_link="${CFG}/${W25_LINK_NAME}"
w_real="${CFG}/${W25_REAL_NAME}"
if [[ ! -L "${w_link}" ]]; then
  echo "error: 25km 要求 ${W25_LINK_NAME} 为软链接，指向 ${W25_REAL_NAME}（当前不是软链或不存在）" >&2
  exit 1
fi
if [[ "$(readlink "${w_link}")" != "${W25_REAL_NAME}" ]]; then
  echo "error: ${W25_LINK_NAME} 应指向 ${W25_REAL_NAME}，实际: $(readlink "${w_link}")" >&2
  exit 1
fi
if [[ ! -f "${w_real}" || -L "${w_real}" ]]; then
  echo "error: ${W25_REAL_NAME} 应为普通文件（25km 真权重）" >&2
  exit 1
fi

if [[ ${#missing[@]} -gt 0 ]]; then
  echo "error: ${CFG} 文件不齐（25km+100km 共 8 个实体文件），缺失：" >&2
  for m in "${missing[@]}"; do
    echo "  - ${m}" >&2
  done
  exit 1
fi

echo "cfengwu_data_duplication: CFG=${CFG}"
echo "cfengwu_data_duplication: 8 data files + ${W25_LINK_NAME} -> ${W25_REAL_NAME} OK"

mkdir -p "${CFG}"

# 若某分段 .i 的实体文件与 25km 软链均已存在且指向正确，则该段视为已有备份
backup_segment_complete() {
  local i="$1"
  local base sl
  for base in "${REQUIRED_FILES[@]}"; do
    if [[ ! -f "${CFG}/${base}.${i}" ]]; then
      return 1
    fi
  done
  sl="${CFG}/${W25_LINK_NAME}.${i}"
  if [[ ! -L "${sl}" ]] || [[ "$(readlink "${sl}")" != "${W25_REAL_NAME}.${i}" ]]; then
    return 1
  fi
  return 0
}

all_backups_complete=true
for ((i = 1; i <= N; i++)); do
  if ! backup_segment_complete "${i}"; then
    all_backups_complete=false
    break
  fi
done

if [[ "${all_backups_complete}" == true ]]; then
  echo "cfengwu_data_duplication: .1..${N} 备份已齐全，跳过复制，仅做 checksum 校验"
else
  echo "cfengwu_data_duplication: creating suffixed copies .1 .. .${N} (已有分段则跳过该段)"
  for ((i = 1; i <= N; i++)); do
    if backup_segment_complete "${i}"; then
      echo "  skip .${i}: backup already exists, not copying"
      continue
    fi
    for base in "${REQUIRED_FILES[@]}"; do
      src="${CFG}/${base}"
      dst="${CFG}/${base}.${i}"
      cp -a "${src}" "${dst}"
      echo "  ok: ${dst}"
    done
    # 25km：分段软链与无后缀时一致，指向对应 weights_1440x721.bin.N
    ln -sfn "${W25_REAL_NAME}.${i}" "${CFG}/${W25_LINK_NAME}.${i}"
    echo "  ok: ${W25_LINK_NAME}.${i} -> ${W25_REAL_NAME}.${i}"
  done
fi

echo "cfengwu_data_duplication: verifying md5sum (source == each backup)..."
verify_fail=0
for ((i = 1; i <= N; i++)); do
  for base in "${REQUIRED_FILES[@]}"; do
    src="${CFG}/${base}"
    dst="${CFG}/${base}.${i}"
    sum_src="$(md5sum "${src}" | awk '{print $1}')"
    sum_dst="$(md5sum "${dst}" | awk '{print $1}')"
    if [[ "${sum_src}" != "${sum_dst}" ]]; then
      echo "error: md5 mismatch ${base} vs ${base}.${i}" >&2
      echo "  src ${sum_src}  dst ${sum_dst}" >&2
      verify_fail=1
    else
      echo "  md5 ok: ${base}.${i} == ${base} (${sum_src})"
    fi
  done
  # 软链指向正确（内容已由 weights_1440x721.bin.N 校验）
  if [[ "$(readlink "${CFG}/${W25_LINK_NAME}.${i}")" != "${W25_REAL_NAME}.${i}" ]]; then
    echo "error: symlink ${W25_LINK_NAME}.${i} 应指向 ${W25_REAL_NAME}.${i}" >&2
    verify_fail=1
  else
    echo "  symlink ok: ${W25_LINK_NAME}.${i} -> ${W25_REAL_NAME}.${i}"
  fi
done

if [[ "${verify_fail}" -ne 0 ]]; then
  echo "error: md5sum/symlink verification failed" >&2
  exit 1
fi

echo "done. md5sum and 25km symlink checks passed for all backups."
