"""Project the excess (SE - K(m) ME) for m_ppi in a range onto
   Q (5LHe: narrow peak at -3.1 MeV) and T = Q - (m_ppi - m_Lambda) = k*^2/2mu-like kinetic energy (low-k* enhancement: peak at T~0)."""
import math, sys, json
from qspec import load, excess
d0 = sys.argv[1]; MLAM = 1.115683
out = {}
for name, a, b in (('tight', 'tight', None), ('imp5', 'imp5', None), ('imp5\\tight', 'imp5', 'tight')):
    da = load('%s/qm_%s.txt' % (d0, a)); qs, ms, Ka = excess(da)
    db = load('%s/qm_%s.txt' % (d0, b)) if b else None
    if db: _, _, Kb = excess(db)
    for mlab, (mlo, mhi) in (('low 1.100-1.1125', (1.100, 1.1125)), ('high 1.116-1.125', (1.116, 1.125))):
        for var in ('Q', 'T'):
            H = {}
            for q in qs:
                for m in ms:
                    if not (mlo <= m < mhi): continue
                    x = q if var == 'Q' else q-(m-MLAM)
                    k = math.floor(x/0.001)
                    s = da[(q, m)][0]; e = Ka[m]*da[(q, m)][1]
                    if db: s -= db[(q, m)][0]; e -= Kb[m]*db[(q, m)][1]
                    h = H.setdefault(k, [0, 0]); h[0] += s; h[1] += e
            rows = [(k, H[k][0], H[k][1]) for k in sorted(H) if -10 <= k < 12]
            out['%s|%s|%s' % (name, mlab, var)] = rows
            print('== %-11s m %-17s  %s [MeV]: excess (SE-E) ± sqrt(SE)' % (name, mlab, var))
            print('   ' + ' '.join('%+d:%+.0f±%.0f' % (k, s-e, math.sqrt(max(s, 1))) for k, s, e in rows if -9 <= k <= 6))
json.dump(out, open('%s/qproj.json' % d0, 'w'))
