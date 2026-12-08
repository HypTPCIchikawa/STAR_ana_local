#!/bin/bash
set -euo pipefail
work="$1"
id="$2"
project="$3"
conf="$4"
list="$5"
read_expected="$6"
stored_expected="$7"
limit="$8"
attempt="$9"
pending="$work/outputs/$id.$attempt.partial.root"
out="$work/outputs/$id.root"
test ! -e "$out"
test ! -e "$pending"
local_stage=$(mktemp -d /tmp/he4_m6_stage.XXXXXXXX)
trap 'rm -rf -- "$local_stage"' EXIT
list_local="$local_stage/input.list"
while IFS= read -r src; do
    test -n "$src"
    name="$local_stage/${src##*/}"
    test ! -e "$name"
    printf "[xrootd start] %s %s\n" "$(date -Iseconds)" "${src##*/}"
    xrdcp --nopbar --retry 2 "$src" "$name"
    printf "[xrootd done] %s %s\n" "$(date -Iseconds)" "${src##*/}"
    test -s "$name"
    printf '%s\n' "$name" >> "$list_local"
done < "$list"
cd "$project"
bash script/singularity_run_anaFemtoLambda_4He_tree.sh "$conf" "$list_local" "$pending" "$id" "$limit" > "$work/logs/$id.$attempt.analysis.log" 2>&1
python3 - "$work/logs/$id.$attempt.analysis.log" "$id" "$read_expected" "$stored_expected" "$limit" "$pending" <<'PY'
import re,sys
from pathlib import Path
log,id,expected,n_store,limit,out=sys.argv[1:]
t=Path(log).read_text(errors='replace')
r=re.findall(re.escape('FemtoLambda job='+id)+r' requested=(\d+) completed=(\d+) reconstructed=(\d+) status=(\d+)',t)
assert len(r)==1,(id,r)
a,b,c,s=map(int,r[0])
assert a==b>0 and c>0 and s==0,(id,r)
assert not any(x in t for x in ('Encountered invalid entry or I/O error','Error in <TFile::ReadBuffer>','Segmentation violation')),id
if int(limit)>0:
    assert a==int(limit),(id,r)
if int(expected)>0:
    assert a==int(expected) and c==int(n_store),(id,r)
with Path(out).open('rb') as f:
    assert f.read(4)==b'root'
PY
mv -T "$pending" "$out"
printf 'PRODUCER_VERIFIED %s\n' "$id"
