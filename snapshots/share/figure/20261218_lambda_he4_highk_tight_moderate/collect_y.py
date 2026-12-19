"""He4 YLab < -0.5 vs > -0.5: Method 5 / Method 6 CFs (tight, moderate; k* 0-1.0 GeV/c; 0-60%, 0-20%, 20-60%) from
purity_model_study/fits_y/<lowy|highy>/Tfx_h1 (Poisson likelihood, threshold x pol2 background and double Gauss fixed from
the same sample's ME, purity window +-1 bin), with period-jackknife errors of window means and slopes.
Writes data/cfy_<y>_<cut>_<group>_<method>.tsv and numbers_y.json."""
import json, sys, math, statistics
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
REPO = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer')
sys.path.insert(0, str(REPO/'star_local/snapshots/tools/kfparticle_summary'))
from method6_statistics import analyze_group
import yaml
S = REPO/'rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study'
D = Path(__file__).resolve().parent
NORM = yaml.safe_load((REPO/'star_local/scripts/lambda_he4_method6/method6_settings.yaml').read_text())['base']['normalization']
GROUPS = ('c00_60', 'c00_20', 'c20_60')
WINDOWS = {'lowk 0-0.10': (0.0, 0.10), 'high 0.50-0.60': (0.50, 0.60), 'high 0.60-1.00': (0.60, 1.00),
           'high 0.60-0.80': (0.60, 0.80), 'high 0.80-1.00': (0.80, 1.00)}

def load(args):
    y, cut, prof = args
    f = json.loads((S/'fits_y'/y/'Tfx_h1'/cut/prof/'purity_fit_review.json').read_text())
    out = {}
    for g in f['groups']:
        if g['id'] not in GROUPS: continue
        m = analyze_group(g, f['settings'], NORM, [0.0, 1.0], [0.0, 0.3])['methods']
        e = g['kstarEdges']
        out[g['id']] = {k: [(e[i], e[i+1], q['cf'] and q['cf']['value'], q['cf'] and q['cf']['error']) for i, q in enumerate(m[k]['points'])]
                        for k in ('method5', 'method6')}
    return args, out

def window(rows, lo, hi):
    v = [(c, s) for a, b, c, s in rows if a >= lo-1e-9 and b <= hi+1e-9 and c is not None and s]
    if not v: return None
    w = sum(1/s**2 for c, s in v); return sum(c/s**2 for c, s in v)/w, 1/math.sqrt(w)

def slope(rows, lo, hi):
    v = [((a+b)/2-0.75, c, s) for a, b, c, s in rows if a >= lo-1e-9 and b <= hi+1e-9 and c is not None and s]
    W = sum(1/s**2 for x, c, s in v); Sx = sum(x/s**2 for x, c, s in v); Sy = sum(c/s**2 for x, c, s in v)
    Sxx = sum(x*x/s**2 for x, c, s in v); Sxy = sum(x*c/s**2 for x, c, s in v); det = W*Sxx-Sx*Sx
    return (W*Sxy-Sx*Sy)/det, math.sqrt(W/det)

profs = ['all'] + sorted(p.name for p in (S/'fits_y'/'lowy'/'Tfx_h1'/'tight').glob('omit_period_*'))
jobs = [(y, c, p) for y in ('lowy', 'highy') for c in ('tight', 'moderate') for p in profs]
with ProcessPoolExecutor(12) as ex: R = dict(ex.map(load, jobs))
res = {}
for y in ('lowy', 'highy'):
    for cut in ('tight', 'moderate'):
        for g in GROUPS:
            for meth in ('method5', 'method6'):
                rows = R[(y, cut, 'all')][g][meth]
                with open(D/'data'/('cfy_%s_%s_%s_%s.tsv' % (y, cut, g, meth)), 'w') as f:
                    for a, b, c, s in rows: f.write('%.3f %.3f %.3f %s %s\n' % (a, b, (a+b)/2, 'nan' if c is None else '%.5f' % c, 'nan' if s is None else '%.5f' % s))
                names = list(WINDOWS) + ['slope 0.50-1.00', 'm5-m6 high 0.50-1.00']
                for name in names:
                    def val(p):
                        r = R[(y, cut, p)][g]
                        if name.startswith('slope'): return slope(r[meth], 0.5, 1.0)[0]
                        if name.startswith('m5-m6'):
                            a = window(r['method5'], 0.5, 1.0); b = window(r['method6'], 0.5, 1.0); return a and b and a[0]-b[0]
                        w = window(r[meth], *WINDOWS[name]); return w and w[0]
                    v0 = val('all')
                    xs = [x for x in (val(p) for p in profs[1:]) if x is not None]; N = len(profs)-1; n = len(xs)
                    jk = math.sqrt((N-1)/n*sum((x-statistics.mean(xs))**2 for x in xs)) if n > 1 else None
                    res['%s|%s|%s|%s|%s' % (y, cut, g, meth, name)] = dict(value=v0, jk=jk, n=n)
json.dump(res, open(D/'numbers_y.json', 'w'), indent=1)
for k, v in res.items():
    if 'method5' in k and ('0.60-1.00' in k or 'slope' in k or 'lowk' in k): print('%-55s %.4f ± %.4f' % (k, v['value'], v['jk']))
print('COLLECT_Y_DONE')
