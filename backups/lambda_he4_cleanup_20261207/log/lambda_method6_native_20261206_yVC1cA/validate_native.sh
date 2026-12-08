#!/bin/bash
set -euo pipefail
repo="$1"
reference="$2"
work="$3"
cd "$repo"
profile=config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6
bash script/singularity_make.sh "${profile}_moderate_write.yaml" --no-clean -j4 > "$work/build.log" 2>&1
echo 'METHOD6_NATIVE_BUILD_PASS'
source_list="$reference/mass/pilot/pico.list"
if [[ $(wc -l < "$source_list") -ne 1 ]]; then
    exit 3
fi
stage=$(mktemp -d /tmp/he4_native_validation.XXXXXXXX)
trap 'rm -rf -- "$stage"' EXIT
url=$(cat "$source_list")
xrdcp --nopbar --retry 3 "$url" "$stage/pilot.picoDst.root" > "$work/pico_copy.log" 2>&1
printf '%s\n' "$stage/pilot.picoDst.root" > "$stage/pico.list"
printf '%s\n' "$url" > "$work/pico_input.list"
out="$repo/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/nativeValidation20261206"
mkdir -p "$out"
for cut in moderate imp5; do
    producer="${profile}_${cut}_write.yaml"
    replay="${profile}_${cut}_replay.yaml"
    stamp="Native20261206${cut}"
    python3 script/generate_joblist_from_list.py --mainconf "$producer" \
        --input "$work/pico_input.list" --files-per-subjob 1 \
        --label "${stamp}Write" --output-dir "$out"
    tree="$out/${cut}_producer.root"
    bash script/singularity_run_anaFemtoLambda_4He_tree.sh "$producer" "$stage/pico.list" \
        "$tree" "${stamp}Write" 20000 > "$work/${cut}_write.log" 2>&1
    rg 'requested=20000 completed=20000 reconstructed=[1-9][0-9]* status=0' "$work/${cut}_write.log"
    printf '%s\n' "$tree" > "$work/${cut}_tree.list"
    python3 script/generate_joblist_from_list.py --mainconf "$replay" \
        --input "$work/${cut}_tree.list" --files-per-subjob 1 \
        --label "${stamp}Replay" --output-dir "$out"
    result="$out/${cut}_replay.root"
    bash script/singularity_run_anaFemtoLambda_4He_tree.sh "$replay" "$work/${cut}_tree.list" \
        "$result" "${stamp}Replay" -1 > "$work/${cut}_replay.log" 2>&1
    /usr/bin/python3 - "$work/${cut}_write.log" "$work/${cut}_replay.log" <<'PY'
from pathlib import Path
import re,sys
first, second=(Path(x).read_text(errors='replace') for x in sys.argv[1:])
expected=int(re.search(r'requested=20000 completed=20000 reconstructed=(\d+) status=0',first)[1])
assert re.search(rf'requested={expected} completed={expected} available={expected} status=0 ',second)
print('METHOD6_NATIVE_EVENT_COUNTS_PASS',expected)
PY
    cp "$reference/report/mass_macros/MakeLowYMethod6Input.C" "$work/${cut}_projection.C"
    # Use the existing projection validator by its ROOT entry-point name.
    mkdir "$work/projection_$cut"
    mv "$work/${cut}_projection.C" "$work/projection_$cut/MakeLowYMethod6Input.C"
    printf '%s\n' "$result" > "$work/${cut}_replay.list"
    macro="$work/projection_$cut/MakeLowYMethod6Input.C"
    bash script/singularity_root_batch.sh "$replay" root4star -l -b -q \
        "$macro+(\"$work/${cut}_replay.list\",\"$out/${cut}_mass.root\")" > "$work/${cut}_mass.log" 2>&1
    rg 'LOW_Y_METHOD6_INPUT_PASS' "$work/${cut}_mass.log"
done
echo 'METHOD6_NATIVE_WORKFLOW_PASS'
