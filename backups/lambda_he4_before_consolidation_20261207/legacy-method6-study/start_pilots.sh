#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec python3 -u run_pilots.py >pilot_launch.log 2>&1
