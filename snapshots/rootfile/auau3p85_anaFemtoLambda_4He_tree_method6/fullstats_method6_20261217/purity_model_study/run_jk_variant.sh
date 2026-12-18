#!/bin/bash
# run_jk_variant.sh <variant>: fit every omit_period profile of tight/moderate/imp5, then run the jackknife.
S=$(cd $(dirname $0); pwd); v=$1
P=$S/../profiles
for c in tight moderate imp5; do for p in $(ls -d $P/$c/omit_period_* | xargs -n1 basename); do
  [ -f $S/fits/$v/$c/$p/purity_fit_review.json ] && { echo "SKIP $v $c $p"; continue; }
  bash $S/run_variant.sh $c $p $v
done; done
python3 $S/jackknife_variant.py $v > $S/jackknife_${v}_allbins.txt 2>&1 && echo JK_DONE $v
