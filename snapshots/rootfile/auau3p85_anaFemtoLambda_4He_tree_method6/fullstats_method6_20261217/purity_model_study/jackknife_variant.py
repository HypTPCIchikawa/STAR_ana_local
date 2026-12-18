"""Period jackknife of Method 5 CF differences (cut - tight) for a fit variant; also Method 6 from the same fits."""
import json, sys, math, statistics
from pathlib import Path
REPO = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer')
sys.path.insert(0, str(REPO/'star_local/snapshots/tools/kfparticle_summary'))
from method6_statistics import analyze_group
import yaml
S = Path(__file__).resolve().parent
setup = yaml.safe_load((REPO/'star_local/scripts/lambda_he4_method6/method6_settings.yaml').read_text())
v = sys.argv[1]
profs = ['all'] + sorted(p.name for p in (S/'fits'/v/'tight').glob('omit_period_*'))
R = {}
for c in ('tight', 'moderate', 'imp5'):
    for p in profs:
        f = json.loads((S/'fits'/v/c/p/'purity_fit_review.json').read_text()); g = [x for x in f['groups'] if x['id'] == 'c00_60'][0]
        m = analyze_group(g, f['settings'], setup['base']['normalization'], setup['base']['plot_x_range'], setup['comparison_range'])['methods']
        R[(c, p)] = {k: ([q['cf'] and q['cf']['value'] for q in m[k]['points'][:15]] + [m[k]['integrated']['cf'] and m[k]['integrated']['cf']['value']],
                         [q['cf'] and q['cf']['error'] for q in m[k]['points'][:15]] + [m[k]['integrated']['cf'] and m[k]['integrated']['cf']['error']]) for k in ('method5', 'method6')}
out = {}
missing = {}
labels = ['%.2f-%.2f' % (0.02*i, 0.02*(i+1)) for i in range(15)] + ['int 0-0.3']
for meth in ('method5', 'method6'):
    print('==', v, meth, '(c00_60)  value±stat ; cut - tight ± period jackknife (pull)')
    for i in range(16):
        s = '%-10s tight %.3f±%.3f' % (labels[i], R[('tight', 'all')][meth][0][i], R[('tight', 'all')][meth][1][i])
        for c in ('moderate', 'imp5'):
            d0 = R[(c, 'all')][meth][0][i] - R[('tight', 'all')][meth][0][i]
            # A profile whose fit is invalid (value None) is left out. The delete-1 jackknife variance
            # (N-1)/N * sum over N samples is then estimated from the n available samples as (N-1)/n * sum.
            ds = [R[(c, p)][meth][0][i] - R[('tight', p)][meth][0][i] for p in profs[1:]
                  if R[(c, p)][meth][0][i] is not None and R[('tight', p)][meth][0][i] is not None]
            N = len(profs) - 1; n = len(ds); mu = statistics.mean(ds); e = math.sqrt((N-1)/n*sum((x-mu)**2 for x in ds))
            if n < N: missing[(meth, c, i)] = N - n
            out[(meth, c, i)] = (d0, e)
            s += ' | %s %.3f±%.3f  d=%+.3f±%.3f (%+.1fσ)' % (c, R[(c, 'all')][meth][0][i], R[(c, 'all')][meth][1][i], d0, e, d0/e if e else float('nan'))
        print(s)
json.dump({'%s|%s|%d' % k: v for k, v in out.items()}, open(S/('jackknife_%s.json' % v), 'w'))
if missing: print('profiles left out (invalid fit):', {'%s|%s|%d' % k: v for k, v in missing.items()})
json.dump({'%s|%s' % k: v for k, v in R.items() if k[1] == 'all'}, open(S/('central_%s.json' % v), 'w'))
