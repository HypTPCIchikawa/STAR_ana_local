#!/bin/bash
set -euo pipefail
work="$1"
id="$2"
project="$3"
conf="$4"
input="$5"
events="$6"
out="$work/outputs/$id.root"
test ! -e "$out"
pending="$work/outputs/$id.partial.root"
test ! -e "$pending"
cd "$project"
bash script/singularity_run_anaFemtoLambda_4He_tree.sh "$conf" "$input" "$pending" "$id" "$events" > "$work/logs/$id.analysis.log" 2>&1
grep -Eq "FemtoLambda tree replay job=$id requested=$events completed=$events available=[0-9]+ status=0 " "$work/logs/$id.analysis.log"
test -s "$pending"
mv -T "$pending" "$out"
printf 'REPLAY_VERIFIED %s %s\n' "$id" "$events"
