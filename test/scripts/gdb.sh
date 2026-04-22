#!/usr/bin/env bash

# ==============================
# GDB Wrapper (NO Guile noise)
# ==============================

# 🔥 关键：彻底关闭 Guile 自动编译
export GUILE_AUTO_COMPILE=0

# 可选：避免写 cache（更干净）
export GUILE_LOAD_COMPILED_PATH=/dev/null

GDB_OPTS=(
  # 关闭 Guile 脚本加载
  -iex "set auto-load guile-scripts off"

  # 常规优化
  -iex "set pagination off"
  -iex "set confirm off"
  -iex "set print thread-events off"
)

exec gdb "${GDB_OPTS[@]}" "$@"

# bash ../scripts/gdb.sh -p