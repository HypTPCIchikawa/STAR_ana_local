"""Look for 5LHe -> 4He + p + pi- in the SE (k*, m_ppi) plane: excess = SE - K(m)*ME, K(m) = SE/ME at k* 0.4-0.5 per mass bin.
A 3-body mass fixed at M(5LHe) = m(4He)+m(Lambda)-B_Lambda = 3.72738+1.11568-0.00312 = 4.83994 GeV gives the ridge
m_ppi(k*) = sqrt((M - sqrt(m4He^2+k*^2))^2 - k*^2)."""
import math, sys, json
from collections import defaultdict
MHE, MLAM, BL = 3.72738, 1.115683, 0.00312
M5 = MHE+MLAM-BL
ridge = lambda k: math.sqrt((M5-math.sqrt(MHE**2+k*k))**2-k*k)
def load(c):
    d = {}
    for l in open('map_%s.txt' % c):
        if l[0] == '#': continue
        k, m, s, e = map(float, l.split()); d[(round(k, 4), round(m, 5))] = (s, e)
    return d
KB = [(0.00, 0.04), (0.04, 0.08), (0.08, 0.12), (0.12, 0.16), (0.16, 0.20), (0.20, 0.25), (0.25, 0.30)]
MB = [(1.080+0.003*i, 1.083+0.003*i) for i in range(16)]     # 3 MeV mass bins 1.080-1.128
out = {}
for c in ('tight', 'moderate', 'imp5'):
    d = load(c)
    ks = sorted({k for k, m in d}); ms = sorted({m for k, m in d})
    K = {}
    for m in ms:
        s = sum(d[(k, m)][0] for k in ks if 0.4 <= k < 0.5); e = sum(d[(k, m)][1] for k in ks if 0.4 <= k < 0.5)
        K[m] = s/e if e else 0
    for klo, khi in KB:
        for mlo, mhi in MB:
            S = E = 0
            for k in ks:
                if not (klo <= k < khi): continue
                for m in ms:
                    if mlo <= m < mhi: S += d[(k, m)][0]; E += K[m]*d[(k, m)][1]
            out[(c, klo, mlo)] = (S, E)
json.dump({'%s|%.2f|%.3f' % k: v for k, v in out.items()}, open('ridge.json', 'w'))
for nm, a, b in (('tight', 'tight', None), ('imp5', 'imp5', None), ('imp5\\tight', 'imp5', 'tight'), ('imp5\\moderate', 'imp5', 'moderate')):
    print('== %s : (SE-E)/sqrt(SE)  per 3 MeV mass bin;  * marks the predicted 5LHe ridge (k* bin centre)' % nm)
    print('k* \\ m   ' + ' '.join('%6.3f' % (m+0.0015) for m, _ in MB))
    for klo, khi in KB:
        r = ridge((klo+khi)/2); row = '%.2f-%.2f' % (klo, khi)
        for mlo, mhi in MB:
            S, E = out[(a, klo, mlo)]
            if b: S2, E2 = out[(b, klo, mlo)]; S, E = S-S2, E-E2
            z = (S-E)/math.sqrt(max(S, 1)) if S > 0 else 0
            row += ' %5.1f%s' % (z, '*' if mlo <= r < mhi else ' ')
        print(row)
