#!/bin/bash
set -eo pipefail
cd "$1"
source "$HOME/DIDA-master/kp.sourceme" >&2
source ./dida_job.env >&2
exec "$FE_PYTHON" -u "$(dirname "$0")/transport.py" "$2"
