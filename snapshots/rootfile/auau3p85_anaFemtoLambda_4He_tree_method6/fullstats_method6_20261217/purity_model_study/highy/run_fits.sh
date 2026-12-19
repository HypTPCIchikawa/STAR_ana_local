#!/bin/bash
# Tfx_h1 fits for He4 YLab < -0.5 (lowy) and > -0.5 (highy), tight and moderate, all + 23 omit profiles,
# with the extra group c00_20 (cent9 6-8). Output: purity_model_study/fits_y/<lowy|highy>/Tfx_h1/<cut>/<profile>.
S=/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study
one(){ y=$1 c=$2 p=$3
  f=$S/fits_y/$y/Tfx_h1/$c/$p/fit.log; grep -q EXTRACT_PURITY_FIT_REVIEW_COMPLETE $f 2>/dev/null && { echo "SKIP $y $c $p"; return; }
  if [ $y = highy ]; then export MH_INPUT_NAME=high_y_mass.root THR_PARAMS=highy/thr_shape_params.txt; else export MH_INPUT_NAME=low_y_mass.root THR_PARAMS=thr_shape_params.txt; fi
  FITS_DIR=fits_y/$y EXTRA_GROUPS="c00_20 6 8" bash $S/run_variant.sh $c $p Tfx_h1 | sed "s/^/$y /"; }
export -f one; export S
for y in lowy highy; do for c in tight moderate; do for p in all $(ls $S/../profiles/$c | grep omit_period); do echo $y $c $p; done; done; done | xargs -P 6 -n 3 bash -c 'one "$0" "$1" "$2"'
echo FITS_Y_DONE
