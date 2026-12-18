"""(Q, m_ppi) excess grid (1 MeV x 1 MeV) and the 5LHe window count. Usage: qgrid.py <dir with qm_*.txt>"""
import math, sys, json
from qspec import load, excess
d0 = sys.argv[1] if len(sys.argv) > 1 else '.'
res = {}
for name, a, b in (('tight', 'tight', None), ('moderate', 'moderate', None), ('imp5', 'imp5', None), ('imp5\\tight', 'imp5', 'tight')):
    da = load('%s/qm_%s.txt' % (d0, a)); qs, ms, Ka = excess(da)
    db = load('%s/qm_%s.txt' % (d0, b)) if b else None
    if db: _, _, Kb = excess(db)
    def cell(qlo, qhi, mlo, mhi):
        S = E = 0
        for q in qs:
            if not (qlo <= q < qhi): continue
            for m in ms:
                if mlo <= m < mhi:
                    S += da[(q, m)][0]; E += Ka[m]*da[(q, m)][1]
                    if db: S -= db[(q, m)][0]; E -= Kb[m]*db[(q, m)][1]
        return S, E
    print('== %s : (SE-E)/sqrt(SE) on (Q rows, m columns); 5LHe expected at Q=-3.1 MeV, m<=1.1126' % name)
    mcols = [1.100 + 0.002*i for i in range(13)]
    print('Q\\m      ' + ''.join('%6.3f' % (m+0.001) for m in mcols))
    for i in range(14):
        qlo = -0.008 + 0.001*i
        row = '%+5.1f    ' % (1000*(qlo+0.0005))
        for m in mcols:
            S, E = cell(qlo, qlo+0.001, m, m+0.002); row += '%6.1f' % ((S-E)/math.sqrt(S) if S > 0 else 0)
        print(row)
    win = cell(-0.0046, -0.0016, 1.095, 1.1125); side = [cell(-0.0076, -0.0046, 1.095, 1.1125), cell(-0.0016, 0.0014, 1.095, 1.1125)]
    res[name] = dict(win=win, sideLow=side[0], sideHigh=side[1])
    print('  5LHe window Q -4.6..-1.6 MeV, m 1.095-1.1125: SE %d  E %.1f  excess %+.1f ± %.1f   | Q -7.6..-4.6: %+.1f ± %.1f | Q -1.6..+1.4: %+.1f ± %.1f' % (
        win[0], win[1], win[0]-win[1], math.sqrt(max(win[0], 1)), side[0][0]-side[0][1], math.sqrt(max(side[0][0], 1)), side[1][0]-side[1][1], math.sqrt(max(side[1][0], 1))))
json.dump(res, open('%s/qgrid.json' % d0, 'w'))
