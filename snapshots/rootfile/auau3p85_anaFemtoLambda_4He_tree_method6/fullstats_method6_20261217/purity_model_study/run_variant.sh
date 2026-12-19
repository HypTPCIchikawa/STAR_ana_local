#!/bin/bash
# run_variant.sh <cut> <profile> <variant: h2|h1|dg_h2|dg_h1>  -> purity_model_study/fits/<variant>/<cut>/<profile>/purity_fit_review.json
set -euo pipefail
R=/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer; cd $R
S=rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study
P=rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/profiles
cut=$1 prof=$2 var=$3
# Prefix L = binned Poisson likelihood fit (MH_FIT_OPT=SQNRL0), e.g. Lh2, Lfx_h1
# Prefix M = Poisson likelihood with Minuit2 (MH_MINIMIZER=Minuit2), e.g. Mfx_h1
unset MH_FIT_OPT MH_MINIMIZER MH_CENTER_POL2 MH_BG_THR; base=$var
# Prefix T = Poisson likelihood + threshold background T(x)*pol2 + double Gauss, both shapes fixed from ME
#   (thr_shape_params.txt), e.g. Tfx_h1. ADD_ALLCENT=1 adds the group c00_80 (cent9 bins 0-8, no centrality selection).
if [[ $var == T* ]]; then export MH_FIT_OPT=SQNRL0; base=${var#T}; fi
# Prefix C = Poisson likelihood with centred pol2 (MH_CENTER_POL2=1), e.g. Cfx_h1, Ch2
# Prefix K = chi2 with centred pol2 (closure test of the parameter transform), e.g. Kfx_h1
if [[ $var == K* ]]; then export MH_CENTER_POL2=1; base=${var#K}; fi
if [[ $var == C* ]]; then export MH_FIT_OPT=SQNRL0 MH_CENTER_POL2=1; base=${var#C}; fi
if [[ $var == L* ]]; then export MH_FIT_OPT=SQNRL0; base=${var#L}; fi
if [[ $var == M* ]]; then export MH_FIT_OPT=SQNRL0 MH_MINIMIZER=Minuit2; base=${var#M}; fi
# MH_INPUT_NAME selects the profile input (default low_y_mass.root; high_y_mass.root for He4 YLab > -0.5);
# THR_PARAMS: shape file relative to purity_model_study (default thr_shape_params.txt).
# FITS_DIR the output tree (default fits). EXTRA_GROUPS adds "id min max" groups, separated by ";".
in=${MH_INPUT_NAME:-low_y_mass.root}
out=$S/${FITS_DIR:-fits}/$var/$cut/$prof; rm -rf $out; mkdir -p $out
hw=${var##*h}; sed "s/^slidingHalfWidth .*/slidingHalfWidth $hw/" $P/$cut/all/extract_settings.txt > $out/extract_settings.txt
pp() { awk -v c=$cut -v k="$2" '$1==c{for(i=2;i<=NF;i++){split($i,a,"=");v[a[1]]=a[2]}; n=split(k,K,","); o=v[K[1]]; for(j=2;j<=n;j++)o=o","v[K[j]]; print o}' $S/$1; }
case $base in
  dg_*) export MH_SIGNAL_MODEL=dgaus ;;
  fx_*) export MH_SIGNAL_MODEL=dgfix
        if [[ $var == T* ]]; then export MH_DG_FIX=$(pp ${THR_PARAMS:-thr_shape_params.txt} s1,s2,ratio) MH_BG_THR=$(pp ${THR_PARAMS:-thr_shape_params.txt} mth,c,a)
        else export MH_DG_FIX=$(awk -v c=$cut '$1==c{for(i=1;i<=NF;i++){split($i,a,"=");v[a[1]]=a[2]}; print v["s1"]","v["s2"]","v["ratio"]}' $S/shape_params.txt); fi ;;
  *) unset MH_SIGNAL_MODEL ;;
esac
[[ ${ADD_ALLCENT:-0} == 1 ]] && echo "group c00_80 0 8" >> $out/extract_settings.txt
if [[ -n ${EXTRA_GROUPS:-} ]]; then IFS=";" read -ra EG <<< "$EXTRA_GROUPS"; for g in "${EG[@]}"; do echo "group $g" >> $out/extract_settings.txt; done; fi
echo "fitopt=${MH_FIT_OPT:-SQNR0} minimizer=${MH_MINIMIZER:-default} centerPol2=${MH_CENTER_POL2:-0} bgThr=${MH_BG_THR:-none} allcent=${ADD_ALLCENT:-0} model=${MH_SIGNAL_MODEL:-gaus} fix=${MH_DG_FIX:-} halfWidth=$hw input=$in extraGroups=${EXTRA_GROUPS:-}" > $out/variant.txt
bash script/singularity_root_batch.sh config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_${cut}_replay.yaml root4star -l -b -q \
  "$S/macros/ExtractPurityFitReview.C+(\"$R/$P/$cut/$prof/$in\",\"$R/$out\",\"$R/$out/extract_settings.txt\",1.0)" > $out/fit.log 2>&1
grep -q EXTRACT_PURITY_FIT_REVIEW_COMPLETE $out/fit.log && echo "PASS $var $cut $prof" || echo "FAIL $var $cut $prof"
