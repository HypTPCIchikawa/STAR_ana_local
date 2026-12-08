#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p pilot/{outputs,logs}
awk '!seen[$3]++' queue.tsv | while read -r id project conf src full; do
  bash worker.sh "$PWD/pilot" "pilot_$id" "$project" "$conf" "$src" 10000
done
printf 'REPLAY_PILOTS_COMPLETE\n'
test ! -e cluster.txt
condor_submit -terse replay.sub | tee cluster.txt
printf 'REPLAY_SUBMISSION_COMPLETE\n'
