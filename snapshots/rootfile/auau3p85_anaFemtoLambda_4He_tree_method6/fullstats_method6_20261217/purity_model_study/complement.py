"""CF of the Lambdas that pass a looser selection but fail a tighter one (tight ⊂ moderate ⊂ imp5 in every cut).
For each cut: S(k) = Method 5 SE signal pairs, E(k) = ME signal pairs / normalization factor (the SE expected without
correlation; each cut normalized to its own SE in the normalization region). Complement loose\\tight:
CF_x = (S_loose - S_tight) / (E_loose - E_tight). Error: period jackknife (omit-one-period profiles), invalid samples
left out with variance (N-1)/n*sum. Usage: complement.py <variant>"""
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
BINS = [(0, 2), (2, 3), (3, 4), (4, 5), (0, 5), (5, 10), (0, 15)]   # CF-bin index ranges (0.02 GeV/c bins)
LAB = ['0.00-0.04', '0.04-0.06', '0.06-0.08', '0.08-0.10', '0.00-0.10', '0.10-0.20', '0.00-0.30']


def yields(c, p):
    f = json.loads((S/'fits'/v/c/p/'purity_fit_review.json').read_text()); g = [x for x in f['groups'] if x['id'] == 'c00_60'][0]
    m = analyze_group(g, f['settings'], setup['base']['normalization'], setup['base']['plot_x_range'], setup['comparison_range'])['methods']['method5']
    if not m['normalization']['valid']: return None
    fac = m['normalization']['factor']['value']
    se = [y['value'] if y else None for y in m['yields']['SE']]; me = [y['value'] if y else None for y in m['yields']['ME']]
    return se, [x/fac if x is not None else None for x in me]


def cfs(Y, a, b):
    out = []
    for lo, hi in BINS:
        try:
            s = sum(Y[a][0][i] for i in range(lo, hi)) - (sum(Y[b][0][i] for i in range(lo, hi)) if b else 0)
            e = sum(Y[a][1][i] for i in range(lo, hi)) - (sum(Y[b][1][i] for i in range(lo, hi)) if b else 0)
            out.append((s/e, s, e))
        except TypeError:
            out.append(None)
    return out


pairs = [('tight', None), ('moderate', None), ('imp5', None), ('moderate', 'tight'), ('imp5', 'moderate'), ('imp5', 'tight')]
name = lambda a, b: a if not b else '%s\\%s' % (a, b)
res = {}
for p in profs:
    Y = {c: yields(c, p) for c in ('tight', 'moderate', 'imp5')}
    for a, b in pairs:
        res[(name(a, b), p)] = cfs(Y, a, b) if Y[a] and (not b or Y[b]) else [None]*len(BINS)
out = {}
N = len(profs)-1
print('== %s  (0-60%%, Method 5)  CF ± period jackknife;  [signal pairs S, expected E]' % v)
for a, b in pairs:
    nm = name(a, b); line = '%-15s' % nm
    for j, lab in enumerate(LAB):
        c0 = res[(nm, 'all')][j]
        xs = [res[(nm, p)][j][0] for p in profs[1:] if res[(nm, p)][j] is not None]
        n = len(xs); mu = statistics.mean(xs); e = math.sqrt((N-1)/n*sum((x-mu)**2 for x in xs))
        out['%s|%s' % (nm, lab)] = dict(cf=c0[0], err=e, S=c0[1], E=c0[2], n=n)
        line += ' | %s %.3f±%.3f [%.0f/%.0f]%s' % (lab, c0[0], e, c0[1], c0[2], '' if n == N else '(n=%d)' % n)
    print(line)
json.dump(out, open(S/('complement_%s.json' % v), 'w'), indent=0)
