"""Excess SE - K(m)*ME (K from k* 0.4-0.5 per 1-MeV mass bin) in mass regions, per k* slice; counts ± sqrt(SE)."""
import math, json
from ridge import load, ridge
REG = [('SB low 1.085-1.104', 1.085, 1.104), ('flank 1.107-1.113', 1.107, 1.113), ('peak 1.113-1.119', 1.113, 1.119),
       ('high 1.119-1.125', 1.119, 1.125), ('SB high 1.130-1.150', 1.130, 1.150)]
KB = [(0.0, 0.04), (0.04, 0.08), (0.08, 0.12), (0.12, 0.2), (0.2, 0.3)]
res = {}
for c in ('tight', 'moderate', 'imp5'):
    d = load(c); ks = sorted({k for k, m in d}); ms = sorted({m for k, m in d})
    K = {m: (sum(d[(k, m)][0] for k in ks if 0.4 <= k < 0.5)/max(sum(d[(k, m)][1] for k in ks if 0.4 <= k < 0.5), 1e-9)) for m in ms}
    for kl, kh in KB:
        for nm, lo, hi in REG:
            S = sum(d[(k, m)][0] for k in ks for m in ms if kl <= k < kh and lo <= m < hi)
            E = sum(K[m]*d[(k, m)][1] for k in ks for m in ms if kl <= k < kh and lo <= m < hi)
            res[(c, kl, nm)] = (S, E)
json.dump({'%s|%.2f|%s' % k: v for k, v in res.items()}, open('regions.json', 'w'))
for nm_s, a, b in (('tight', 'tight', None), ('moderate', 'moderate', None), ('imp5', 'imp5', None), ('imp5\\tight', 'imp5', 'tight')):
    print('==', nm_s, ': excess counts (SE/E ratio)')
    print('%-10s' % 'k*' + ''.join('%26s' % r[0] for r in REG))
    for kl, kh in KB:
        row = '%.2f-%.2f ' % (kl, kh)
        for nm, lo, hi in REG:
            S, E = res[(a, kl, nm)]
            if b: S -= res[(b, kl, nm)][0]; E -= res[(b, kl, nm)][1]
            row += '%26s' % ('%+.0f±%.0f (%.2f)' % (S-E, math.sqrt(max(S, 1)), S/E if E else 0))
        print(row)
print('ridge m(k*): ' + ', '.join('%.2f:%.4f' % (k, ridge(k)) for k in (0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12)))
