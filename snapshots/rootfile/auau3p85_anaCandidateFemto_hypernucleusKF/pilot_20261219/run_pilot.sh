#!/bin/bash
# Pilot of auau3p85_anaCandidateFemto_hypernucleusKF (interactive): 40 PicoDst of period_00 copied to local /tmp
# (interactive ROOT5 cannot read xrootd), stage 1 per file (6 in parallel), then stage 2 on every store.
set -uo pipefail
cd /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer
P=rootfile/auau3p85_anaCandidateFemto_hypernucleusKF/pilot_20261219
PICO=/tmp/claude-102335/s/044301233512/scratchpad/pilot_pico
M1=config/mainconf/main_auau3p85_anaCandidateFemto_hypernucleusKF_candidateStore.yaml
M2=config/mainconf/main_auau3p85_anaCandidateFemto_hypernucleusKF_trees.yaml
mkdir -p $PICO $P/store $P/log
awk '{print $1}' log/lambda_method6_production_20261208/inputs/period_00.list | head -40 > $P/pilot_input_urls.list
run_one() {
  local url="$1" name local
  name=$(basename "$url" .picoDst.root)
  local=$PICO/$name.picoDst.root
  [[ -s $P/store/$name.root ]] && return 0
  timeout 1200 xrdcp -s -f "$url" "$local" || { echo "XRDCP_FAIL $name"; return 1; }
  /usr/bin/time -f "%e s %M kB" ./script/singularity_run_anaCandidateFemto.sh "$local" $P/store/$name.root $name -1 $M1 \
      > $P/log/$name.log 2>&1 || echo "RUN_FAIL $name"
  rm -f "$local"
}
export -f run_one; export P PICO M1
xargs -P 6 -I{} bash -c 'run_one "$@"' _ {} < $P/pilot_input_urls.list
ls $P/store/*.root > $P/pilot_stores.list
./script/singularity_run_anaCandidateFemto.sh $P/pilot_stores.list $P/pilot_trees.root pilotTrees -1 $M2 > $P/log/pilot_trees.log 2>&1 \
  && echo STAGE2_DONE || echo STAGE2_FAIL
echo PILOT_FINISHED
