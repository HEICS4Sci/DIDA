#!/bin/bash
set -euo pipefail

if [[ -n "${CCS_ALLOC_FILE:-}" ]]; then
  src_file="${CCS_ALLOC_FILE}"
else
  echo "[ERROR] CCS_ALLOC_FILE is not set" >&2
  exit 1
fi

if [[ ! -f "${src_file}" ]]; then
  echo "[ERROR] source file not found: ${src_file}" >&2
  exit 1
fi

awk '{print $1}' "${src_file}" | sort -u
