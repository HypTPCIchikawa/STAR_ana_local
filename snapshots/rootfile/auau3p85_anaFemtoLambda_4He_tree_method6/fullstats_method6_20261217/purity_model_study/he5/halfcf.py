"""Method-5-style CF from each half of the Lambda signal window (low 1.107-1.116, high 1.116-1.125 GeV/c^2).
5LHe -> 4He p pi- gives m_ppi <= 1.1126 GeV/c^2, i.e. only the low half. Per 0.05 GeV/c purity row:
S_half = centralN_half * (1 - B_half/N_half(window)), B from the same mass fit (variant given). CF normalized at k* 0.40-0.50.
Errors: Poisson of the central counts (SE), propagated. Usage: halfcf.py <variant> [period-profile]"""
import json, math, sys
from pathlib import Path
P = Path(__file__).resolve().parent.parent
v = sys.argv[1]; prof = sys.argv[2] if len(sys.argv) > 2 else 'all'
out = {}
for c in ('tight', 'moderate', 'imp5'):
    d = json.loads((P/'fits'/v/c/prof/'purity_fit_review.json').read_text()); g = [x for x in d['groups'] if x['id'] == 'c00_60'][0]
    rows = {m: g['methods']['method5'][m] for m in ('SE', 'ME')}
    S = {}
    for m in ('SE', 'ME'):
        for r in rows[m]:
            for h in (0, 1, 2):
                if h < 2:
                    N, Nw, B = r['centralNtot'][h], r['windowNtot'][h], r['background'][h]
                else:
                    N, Nw, B = sum(r['centralNtot']), sum(r['windowNtot']), (None if r['background'][0] is None else sum(r['background']))
                p = None if B is None or not Nw else 1-B/Nw
                S[(m, r['bin'], h)] = (N*p if p is not None else None, N, p)
    for h, hn in ((0, 'low'), (1, 'high'), (2, 'full')):
        nse = sum(S[('SE', b, h)][0] for b in (9, 10)); nme = sum(S[('ME', b, h)][0] for b in (9, 10)); K = nme/nse
        for b in range(1, 7):
            s, N, p = S[('SE', b, h)]; e = S[('ME', b, h)][0]
            if s is None or e is None: out['%s|%s|%d' % (c, hn, b)] = None; continue
            cf = s/e*K; err = cf*math.sqrt(N)/N   # dominated by SE counts
            out['%s|%s|%d' % (c, hn, b)] = (cf, err, s)
json.dump(out, open('halfcf_%s_%s.json' % (v, prof), 'w'))
if prof == 'all':
    print('== %s 0-60%%: Method-5-style CF per Lambda-mass half (purity row 0.05 GeV/c)  [S = signal pairs]' % v)
    for c in ('tight', 'moderate', 'imp5'):
        for hn in ('low', 'high', 'full'):
            print('%-8s %-4s ' % (c, hn) + ' '.join('%.2f-%.2f %.3f±%.3f [%4.0f]' % (0.05*(b-1), 0.05*b, *out['%s|%s|%d' % (c, hn, b)]) if out['%s|%s|%d' % (c, hn, b)] else '   n/a   ' for b in range(1, 5)))
