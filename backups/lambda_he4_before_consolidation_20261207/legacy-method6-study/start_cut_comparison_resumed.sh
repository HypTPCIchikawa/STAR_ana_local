#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec python3 -u compare_method6_cuts.py >matched_early81/comparison_resumed.log 2>&1
