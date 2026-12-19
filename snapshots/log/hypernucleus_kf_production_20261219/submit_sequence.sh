#!/bin/bash
# Submit periods one after another with submit_period.sh; after each, check acceptance (FAILED!!, runmeta, queued
# jobs, SUMS keeps the input order); stop at the first problem (no retry).
# Throttle: wait until this user's queue on this schedd is below MAXQ (xrdcp truncation at ~3000 concurrent jobs).
# Usage: submit_sequence.sh <tag> [<tag> ...]
set -uo pipefail
R=/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer
W=$R/log/hypernucleus_kf_production_20261219
IN=$R/log/lambda_method6_production_20261208/inputs
cd "$R"
ts() { TZ=America/New_York date '+%F %T %Z'; }
MAXQ=${MAXQ:-500}
for tag in "$@"; do
  while true; do
    q=$(condor_q yichikawa -af JobStatus 2>/dev/null | grep -cE '^[12]$')
    [ "$q" -lt "$MAXQ" ] && break
    sleep 120
  done
  label="Hyp5KF20261219P${tag}"
  case "$tag" in E*) inputs=$IN/early_${tag#E}.list ;; *) inputs=$IN/period_${tag}.list ;; esac
  echo "[$(ts)] === $tag ($label) ==="
  bash "$W/submit_period.sh" "$tag" > "$W/submit_P${tag}.log" 2>&1
  rc=$?
  echo "[$(ts)] submit_period.sh exit=$rc"
  if [ $rc -ne 0 ]; then echo "STOP: $tag exit=$rc (see submit_P${tag}.log)"; exit 1; fi
  if grep -q 'FAILED!!' "$W/submit_P${tag}.log"; then
    echo "STOP: SUMS dispatch FAILED for $tag (move its runmeta aside before resubmitting)"; exit 1; fi
  meta=$(ls job/run/runmeta/ | grep -E "^runmeta_.*_${label}_[0-9A-F]{32}\.json$" || true)
  if [ -z "$meta" ]; then echo "STOP: no runmeta for $label"; exit 1; fi
  jobid=$(echo "$meta" | head -1 | sed -E 's/.*_([0-9A-F]{32})\.json$/\1/')
  stem="job/run/auau3p85_anaCandidateFemto_hypernucleusKF_${label}${jobid}"
  nq=$(condor_q yichikawa -af Arguments 2>/dev/null | grep -c "${label}${jobid}_")
  nl=$(ls ${stem}_*.list 2>/dev/null | wc -l)
  ls ${stem}_*.list | sed -E 's/.*_([0-9]+)\.list$/\1 &/' | sort -n | cut -d' ' -f2 \
    | xargs awk 'NF{print $1}' > "$W/P${tag}_sums_order.txt"
  if diff -q <(awk 'NF{print $1}' "$inputs") "$W/P${tag}_sums_order.txt" >/dev/null; then order=IDENTICAL; else order=DIFFERS; fi
  echo "[$(ts)] ACCEPTED tag=$tag jobid=$jobid condor_jobs=$nq sums_lists=$nl order=$order"
  if [ "$nl" -eq 0 ] || [ "$nq" -eq 0 ] || [ "$nq" -gt "$nl" ]; then echo "STOP: acceptance check failed for $tag"; exit 1; fi
done
echo "[$(ts)] ALL DONE: $*"
