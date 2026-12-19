"""Data for the overview report: purity vs k* (Tfx_h1, He4 yLab<-0.5, 0-60%), SE/ME k* spectra (signal window),
final CFs copied from the 12/18 high-k* report (period-jackknife numbers in its numbers_y.json)."""
import json, sys, shutil
from pathlib import Path
REPO = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer')
sys.path.insert(0, str(REPO/'star_local/snapshots/tools/kfparticle_summary'))
from method6_statistics import analyze_group
import yaml
S = REPO/'rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study'
H = REPO/'share/figure/20261218_lambda_he4_highk_tight_moderate'
D = Path(__file__).resolve().parent/'data'
NORM = yaml.safe_load((REPO/'star_local/scripts/lambda_he4_method6/method6_settings.yaml').read_text())['base']['normalization']
out = {}
for cut in ('tight', 'moderate'):
    f = json.loads((S/'fits_y/lowy/Tfx_h1'/cut/'all/purity_fit_review.json').read_text())
    g = [g for g in f['groups'] if g['id'] == 'c00_60'][0]
    m = analyze_group(g, f['settings'], NORM, [0.0, 1.0], [0.0, 0.3])['methods']['method5']['purity']
    e = m['edges']
    with open(D/f'purity_{cut}.tsv', 'w') as o:
        for i in range(len(e)-1):
            se, me = m['SE'][i], m['ME'][i]
            o.write('%.3f %.3f %.4f %.6f %.6f %.6f %.6f\n' % (e[i], e[i+1], (e[i]+e[i+1])/2,
                    se['value'], se['error'], me['value'], me['error']))
    # SE / ME k* spectra, signal window, yLab<-0.5 (iy 0-4), 0-60%, summed over periods, 0.02 GeV/c bins
    se = [0.0]*50; me = [0.0]*50
    for line in open(S/f'ythr/dump_{cut}.txt'):
        t = line.split()
        if t[2] != 'signal' or t[3] != 'c00_60' or int(t[4]) > 4: continue
        v = [float(x) for x in t[5:]]; a = se if t[1] == 'SE' else me
        for i in range(50): a[i] += sum(v[4*i:4*i+4])
    with open(D/f'kstar_{cut}.tsv', 'w') as o:
        r = sum(se[20:25])/sum(me[20:25])  # normalization 0.4-0.5 GeV/c
        for i in range(50): o.write('%.3f %.0f %.0f %.4f %.6e\n' % (0.02*i+0.01, se[i], me[i], me[i]*r, r))
    out[cut] = dict(nSE=sum(se), nME=sum(me), nSE_0010=sum(se[:5]))
    for meth in ('method5', 'method6'):
        shutil.copy(H/f'data/cfy_lowy_{cut}_c00_60_{meth}.tsv', D/f'cf_{cut}_{meth}.tsv')
json.dump(out, open(D/'counts.json', 'w'), indent=1); print(out)
