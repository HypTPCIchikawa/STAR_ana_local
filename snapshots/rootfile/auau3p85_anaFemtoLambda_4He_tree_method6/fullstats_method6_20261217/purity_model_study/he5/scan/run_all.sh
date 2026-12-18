#!/bin/bash
# Run he5scan.C on every period list (8 in parallel), then hadd. Usage: run_all.sh
R=/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer; D=$R/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/he5/scan
cd $R
one() { p=$1; [ -f $D/out/$p.root ] && grep -q HE5SCAN_DONE $D/out/$p.log && { echo "SKIP $p"; return; }
  bash script/singularity_root_batch.sh config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_imp5_replay.yaml root4star -l -b -q \
    "$D/he5scan.C+(\"$D/lists/$p.list\",\"$D/out/$p.root\")" > $D/out/$p.log 2>&1
  grep -q HE5SCAN_DONE $D/out/$p.log && echo "PASS $p $(grep -o 'files=[0-9]*' $D/out/$p.log)" || echo "FAIL $p"; }
export -f one; export R D
ls $D/lists | grep period | sed 's/.list//' | xargs -P 8 -I{} bash -c 'one {}'
n=$(ls $D/out/period_*.root | wc -l); echo "outputs $n"
bash script/singularity_root_batch.sh config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_imp5_replay.yaml hadd -f $D/out/all.root $D/out/period_*.root > $D/out/hadd.log 2>&1 && echo HADD_DONE
