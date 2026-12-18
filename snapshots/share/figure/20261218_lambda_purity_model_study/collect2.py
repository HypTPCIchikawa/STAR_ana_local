"""Data for the 2026-12-18 afternoon additions: threshold background, signal yields, half-window CF, 5LHe ridge."""
import json, math, shutil
from pathlib import Path
D = Path(__file__).resolve().parent; (D/'data').mkdir(exist_ok=True)
P = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study')
for c in ('tight', 'moderate', 'imp5'):
    shutil.copy(P/('thrresid_%s.dat' % c), D/'data'/('thrresid_%s.dat' % c))
H = json.loads((P/'he5'/'halfcf_jk_Tfx_h1.json').read_text())
with open(D/'data'/'halfcf.tsv', 'w') as o:
    o.write('# kmid  tight_low err tight_high err  moderate_low err moderate_high err  imp5_low err imp5_high err  tight_full err imp5_full err\n')
    for b in (1, 2, 3):
        vals = [H['%s|%s|%d' % (c, h, b)] for c in ('tight', 'moderate', 'imp5') for h in ('low', 'high')] + [H['tight|full|%d' % b], H['imp5|full|%d' % b]]
        o.write('%.3f ' % (0.05*b-0.025) + ' '.join('%.4f %.4f' % tuple(v) for v in vals) + '\n')
# excess per 3-MeV mass bin, k* slices (from he5/ridge.json)
R = json.loads((P/'he5'/'ridge.json').read_text())
MHE, MLAM, BL = 3.72738, 1.115683, 0.00312; M5 = MHE+MLAM-BL
ridge = lambda k: math.sqrt((M5-math.sqrt(MHE**2+k*k))**2-k*k)
for kl in (0.00, 0.04, 0.08):
    with open(D/'data'/('excess_k%.2f.tsv' % kl), 'w') as o:
        o.write('# mass  tight(S-E) err  imp5minusTight(S-E) err  imp5(S-E) err   ridge at k*-bin centre %.4f\n' % ridge(kl+0.02))
        for i in range(16):
            m = 1.080+0.003*i; key = lambda c: R['%s|%.2f|%.3f' % (c, kl, m)]
            (St, Et), (Si, Ei) = key('tight'), key('imp5')
            o.write('%.4f %.2f %.2f %.2f %.2f %.2f %.2f\n' % (m+0.0015, St-Et, math.sqrt(max(St, 1)), (Si-St)-(Ei-Et), math.sqrt(max(Si-St, 1)), Si-Ei, math.sqrt(max(Si, 1))))
with open(D/'data'/'ridge_curve.tsv', 'w') as o:
    for i in range(0, 41): k = 0.005*i; o.write('%.4f %.5f\n' % (k, ridge(k)))
N2 = dict(yields=json.loads((P/'yields.json').read_text()), comp=json.loads((P/'complement_Cfx_h1.json').read_text()),
          half=H, regions=json.loads((P/'he5'/'regions.json').read_text()),
          thrshape=(P/'thr_shape_params_raw.txt').read_text(), thrparams=(P/'thr_shape_params.txt').read_text(),
          jkT=json.loads((P/'jackknife_Tfx_h1.json').read_text()), jkC=json.loads((P/'jackknife_Cfx_h1.json').read_text()),
          cenT=json.loads((P/'central_Tfx_h1.json').read_text()))
(D/'numbers2.json').write_text(json.dumps(N2, indent=0))
print('COLLECT2_PASS')
