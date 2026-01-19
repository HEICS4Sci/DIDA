#!/bin/sh

# 检查DIDA_PLATFORM是否定义且非空
if [[ -z "$DIDA_PLATFORM" ]]; then
  echo "Error: DIDA_PLATFORM is not set."
  echo "Please run 'source sourceme' to set up the environment."
  exit 1
fi