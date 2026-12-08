#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec >matched_early81/comparison_recovery_20261129.log 2>&1
for n in {1..180}; do
 if ! grep -q '"phase": "attention_required"' matched_early81/{moderate,imp5}/state.json; then
  exec python3 -u compare_method6_cuts.py
 fi
 sleep 1
done
printf '%s\n' 'Recovery did not reach an active stage in both profiles.'
exit 1
