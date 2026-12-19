"""Collect Method 5 / Method 6 CFs (tight, moderate; He4 y_lab < -0.5; k* 0-1.0 GeV/c) from the purity-model-study
fits (variant Tfx_h1: Poisson likelihood, threshold x pol2 background, ME-fixed double Gauss, purity window +-1 bin)
and the production-setting fits (variant h2: chi2, single Gauss, pol2, +-2 bins), with period-jackknife errors.
Writes data/cf_<variant>_<cut>_<group>.tsv and numbers.json."""
import json, sys, math, statistics
from pathlib import Path
REPO = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer')
sys.path.insert(0, str(REPO/'star_local/snapshots/tools/kfparticle_summary'))
from method6_statistics import analyze_group
import yaml
S = REPO/'rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study'
D = Path(__file__).resolve().parent
setup = yaml.safe_load((REPO/'star_local/scripts/lambda_he4_method6/method6_settings.yaml').read_text())
NORM = setup['base']['normalization']
GROUPS = ('c00_60', 'c00_10', 'c10_20', 'c20_60')
WINDOWS = {'lowk 0-0.10': (0.0, 0.10), 'mid 0.30-0.40': (0.30, 0.40), 'norm 0.40-0.50': (0.40, 0.50),
           'high 0.50-0.60': (0.50, 0.60), 'high 0.60-1.00': (0.60, 1.00), 'high 0.60-0.80': (0.60, 0.80), 'high 0.80-1.00': (0.80, 1.00)}

def load(var, cut, prof):
    f = json.loads((S/'fits'/var/cut/prof/'purity_fit_review.json').read_text())
    out = {}
    for g in f['groups']:
        if g['id'] not in GROUPS: continue
        m = analyze_group(g, f['settings'], NORM, [0.0, 1.0], [0.0, 0.3])['methods']
        e = g['kstarEdges']
        out[g['id']] = {k: [(e[i], e[i+1], q['cf'] and q['cf']['value'], q['cf'] and q['cf']['error'])
                            for i, q in enumerate(m[k]['points'])] for k in ('method5', 'method6')}
    return out

def window(rows, lo, hi):
    """Inverse-variance mean of the CF bins inside [lo, hi)."""
    v = [(c, s) for a, b, c, s in rows if a >= lo - 1e-9 and b <= hi + 1e-9 and c is not None and s]
    if not v: return None
    w = sum(1/s**2 for c, s in v); return sum(c/s**2 for c, s in v)/w, 1/math.sqrt(w)

def slope(rows, lo, hi):
    """Weighted straight-line fit CF = a + b (k* - 0.75) over [lo, hi): returns b per GeV/c and its error."""
    v = [((a+b)/2-0.75, c, s) for a, b, c, s in rows if a >= lo-1e-9 and b <= hi+1e-9 and c is not None and s]
    W = sum(1/s**2 for x, c, s in v); Sx = sum(x/s**2 for x, c, s in v); Sy = sum(c/s**2 for x, c, s in v)
    Sxx = sum(x*x/s**2 for x, c, s in v); Sxy = sum(x*c/s**2 for x, c, s in v); det = W*Sxx-Sx*Sx
    return (W*Sxy-Sx*Sy)/det, math.sqrt(W/det)

res = {}
for var in ('Tfx_h1', 'h2'):
    profs = ['all'] + sorted(p.name for p in (S/'fits'/var/'tight').glob('omit_period_*'))
    for cut in ('tight', 'moderate'):
        R = {p: load(var, cut, p) for p in (profs if (S/'fits'/var/cut/profs[-1]).exists() else ['all'])}
        for g in GROUPS:
            for meth in ('method5', 'method6'):
                rows = R['all'][g][meth]
                with open(D/'data'/('cf_%s_%s_%s_%s.tsv' % (var, cut, g, meth)), 'w') as f:
                    for a, b, c, s in rows: f.write('%.3f %.3f %.3f %s %s\n' % (a, b, (a+b)/2, 'nan' if c is None else '%.5f' % c, 'nan' if s is None else '%.5f' % s))
                for name, (lo, hi) in list(WINDOWS.items()) + [('slope 0.50-1.00', (0.5, 1.0)), ('m5-m6 high 0.50-1.00', (0.5, 1.0))]:
                    def val(p):
                        r = R[p][g]
                        if name.startswith('slope'): return slope(r[meth], 0.5, 1.0)[0]
                        if name.startswith('m5-m6'):
                            a = window(r['method5'], 0.5, 1.0); b = window(r['method6'], 0.5, 1.0)
                            return a and b and a[0]-b[0]
                        w = window(r[meth], lo, hi); return w and w[0]
                    v0 = val('all')
                    if name.startswith('slope'): st = slope(R['all'][g][meth], 0.5, 1.0)[1]
                    elif name.startswith('m5-m6'): st = None
                    else: st = window(R['all'][g][meth], lo, hi)[1]
                    xs = [val(p) for p in profs[1:] if p in R]; xs = [x for x in xs if x is not None]
                    N = len(profs)-1; n = len(xs)
                    jk = math.sqrt((N-1)/n*sum((x-statistics.mean(xs))**2 for x in xs)) if n > 1 else None
                    res['%s|%s|%s|%s|%s' % (var, cut, g, meth, name)] = dict(value=v0, stat=st, jk=jk, n=n)
json.dump(res, open(D/'numbers.json', 'w'), indent=1)
for k, v in res.items():
    if k.startswith('Tfx_h1') and '|c00_60|' in k:
        print('%-60s %.4f  stat %s  jk %s' % (k, v['value'], v['stat'] and '%.4f' % v['stat'], v['jk'] and '%.4f' % v['jk']))
print('COLLECT_DONE')
