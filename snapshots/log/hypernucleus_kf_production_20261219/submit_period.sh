#!/bin/bash
# Submit one period of the hypernucleus KFParticle production (one pass, hypernucleus trees only) via SUMS.
# No automatic retry. Usage: submit_period.sh <tag> ; tag: 00..19 or E00..E02 (input lists of the 2026-12-08 production)
set -euo pipefail
tag="$1"
R=/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer
IN=$R/log/lambda_method6_production_20261208/inputs
cd "$R"
case "$tag" in
  E[0-9][0-9]) inputs=$IN/early_${tag#E}.list ;;
  [0-9][0-9])  inputs=$IN/period_${tag}.list ;;
  *) echo "ABORT: bad tag $tag"; exit 1 ;;
esac
[ -s "$inputs" ] || { echo "ABORT: missing input list $inputs"; exit 1; }
mainconf=config/mainconf/main_auau3p85_anaCandidateFemto_hypernucleusKF_production.yaml
label="Hyp5KF20261219P${tag}"
output="rootfile/auau3p85_anaCandidateFemto_hypernucleusKF/production20261219/period_${tag}"
xml="job/joblist/joblist_auau3p85_anaCandidateFemto_hypernucleusKF_${label}.xml"
ts() { TZ=America/New_York date '+%F %T %Z'; }
echo "[$(ts)] tag=$tag label=$label inputs=$inputs ($(grep -c . "$inputs") files)"
if condor_q yichikawa -af Arguments JobSubmitFile 2>/dev/null | grep "${label}[0-9A-F]\{32\}" >/dev/null; then
  echo "ABORT: a queued job already references $label"; exit 2; fi
if ls job/run/runmeta/ 2>/dev/null | grep -E "_${label}_[0-9A-F]{32}" >/dev/null; then
  echo "ABORT: runmeta already exists for $label"; exit 3; fi
if [ -d "$output" ] && ls "$output" | grep '\.root$' >/dev/null; then
  echo "ABORT: $output already has ROOT files"; exit 4; fi
# Soft-quota headroom >= 60 GB (one period writes ~1 GB; the SUMS package ~0.3 GB).
free=$(/usr/lpp/mmfs/bin/mmlsquota -u yichikawa -Y rcf.bnl.gov:gpfs:star-pwg | awk -F: 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR>1&&$h["quotaType"]=="USR"{printf "%.0f\n", ($h["blockQuota"]-$h["blockUsage"]-$h["blockInDoubt"])*1024}')
echo "[$(ts)] soft-quota headroom bytes=$free"
if [ -z "$free" ] || [ "$free" -lt 60000000000 ]; then echo "ABORT: insufficient headroom"; exit 5; fi
python3 script/generate_joblist_from_list.py --mainconf "$mainconf" --input "$inputs" \
  --files-per-subjob 18 --label "$label" --output-dir "$output" --tree-output-dir "$output"
echo "[$(ts)] submitting $xml"
(cd job/run && ./submit.sh "../joblist/$(basename "$xml")")
echo "[$(ts)] submit.sh exit=$?"
ls job/run/runmeta/ | grep -E "^runmeta_.*_${label}_[0-9A-F]{32}\.json$" || echo "WARNING: no runmeta found for $label"
echo "[$(ts)] DONE $label"
