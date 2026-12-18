"""Q = M(4He p pi-) - m(4He) - m(Lambda) spectra from he5scan (k* < 0.3, 0-60%, He4 yLab < -0.5).
Excess = SE - K(m)*ME with K(m) = SE/ME at Q in [0.030, 0.060) GeV per 1-MeV m_ppi row.
5LHe -> 4He p pi- sits at Q = -B = -3.1 MeV for any m_ppi <= 1.1126 GeV/c^2; ordinary Lambda-4He pairs have Q >= m_ppi - m_Lambda."""
import math, json, sys
from collections import defaultdict
def load(fn):
    d = {}
    for l in open(fn):
        q, m, s, e = map(float, l.split()); d[(round(q, 5), round(m, 5))] = (s, e)
    return d
def excess(d):
    qs = sorted({q for q, m in d}); ms = sorted({m for q, m in d})
    K = {}
    for m in ms:
        s = sum(d[(q, m)][0] for q in qs if 0.030 <= q < 0.060); e = sum(d[(q, m)][1] for q in qs if 0.030 <= q < 0.060)
        K[m] = s/e if e else 0
    return qs, ms, K
def main(d0='.'):
    out = {}
    samples = {s: load('%s/qm_%s.txt' % (d0, s)) for s in ('imp5', 'moderate', 'tight')}
    MB = {'below 1.100-1.1125': (1.100, 1.1125), 'flank 1.107-1.1125': (1.107, 1.1125), 'high 1.116-1.125': (1.116, 1.125), 'SB 1.085-1.100': (1.085, 1.100)}
    QB = [(-0.012 + 0.001*i, -0.011 + 0.001*i) for i in range(24)]   # 1-MeV Q bins from -12 to +12 MeV
    for name, (a, b) in (('imp5', ('imp5', None)), ('tight', ('tight', None)), ('imp5\\tight', ('imp5', 'tight')), ('imp5\\moderate', ('imp5', 'moderate'))):
        da = samples[a]; qs, ms, Ka = excess(da)
        db = samples[b] if b else None
        if db: _, _, Kb = excess(db)
        for mb, (mlo, mhi) in MB.items():
            rows = []
            for qlo, qhi in QB:
                S = E = 0
                for q in qs:
                    if not (qlo - 1e-9 <= q - 0.00025 < qhi - 1e-9): continue
                    for m in ms:
                        if mlo <= m < mhi:
                            S += da[(q, m)][0]; E += Ka[m]*da[(q, m)][1]
                            if db: S -= db[(q, m)][0]; E -= Kb[m]*db[(q, m)][1]
                rows.append((qlo, S, E))
            out['%s|%s' % (name, mb)] = rows
    json.dump(out, open('%s/qspec.json' % d0, 'w'))
    for name in ('tight', 'imp5', 'imp5\\tight'):
        for mb in ('below 1.100-1.1125', 'high 1.116-1.125'):
            rows = out['%s|%s' % (name, mb)]
            print('== %s  m_ppi %s : Q[MeV]  SE  expected  (SE-E)/sqrt(SE)' % (name, mb))
            print('   ' + ' '.join('%+4.0f:%3.0f/%5.1f(%+.1f)' % (1000*q+0.5, S, E, (S-E)/math.sqrt(max(S, 1))) for q, S, E in rows if -0.0115 <= q <= 0.0065))

if __name__ == '__main__':
    import sys; main(sys.argv[1] if len(sys.argv) > 1 else '.')
