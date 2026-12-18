"""Q distribution of the excess (SE - K(m) ME) at small relative kinetic energy T = Q - (m_ppi - m_Lambda) (= k*^2/2mu, unaffected by
the m_ppi resolution), with a wide m_ppi window so that no m cut biases Q. Expected:
  5LHe -> 4He p pi-: peak at Q = -B_Lambda = -3.12 MeV with the Lambda-peak resolution shape;
  ordinary Lambda-4He correlation: structure at Q = T + (resolution) >= 0.
A least-squares fit: excess(Q) = A*g(Q+3.12) + C*g(Q-Tbar) + c0, g = ME-fixed double-Gauss shape (per cut)."""
import math, sys, json
from qspec import load, excess
d0 = sys.argv[1]; MLAM = 1.115683; B5 = 0.00312
shape = {'tight': (0.001038, 0.001996, 0.27482), 'moderate': (0.001044, 0.002027, 0.29297), 'imp5': (0.001032, 0.002015, 0.39580)}
def g(x, c):
    s1, s2, r = shape[c]; n = s1*math.sqrt(2*math.pi)+r*s2*math.sqrt(2*math.pi)
    return (math.exp(-0.5*(x/s1)**2)+r*math.exp(-0.5*(x/s2)**2))/n*0.0005   # per 0.5-MeV bin
def solve(A, b):   # small dense linear solve (Gauss)
    n = len(b); M = [row[:]+[b[i]] for i, row in enumerate(A)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i:
                f = M[r][i]/M[i][i]; M[r] = [a-f*c for a, c in zip(M[r], M[i])]
    return [M[i][n]/M[i][i] for i in range(n)]
def inv(A):
    n = len(A); return [solve(A, [1.0 if i == j else 0.0 for i in range(n)]) for j in range(n)]
res = {}
for name, a, b, shp in (('tight', 'tight', None, 'tight'), ('moderate', 'moderate', None, 'moderate'), ('imp5', 'imp5', None, 'imp5'), ('imp5\\tight', 'imp5', 'tight', 'imp5'), ('moderate\\tight', 'moderate', 'tight', 'moderate'), ('imp5\\moderate', 'imp5', 'moderate', 'imp5')):
    da = load('%s/qm_%s.txt' % (d0, a)); qs, ms, Ka = excess(da)
    db = load('%s/qm_%s.txt' % (d0, b)) if b else None
    if db: _, _, Kb = excess(db)
    for Tlo, Thi in ((0.0, 0.003), (0.003, 0.006), (0.0, 0.006)):
        H = {}
        for q in qs:
            if not (-0.012 <= q < 0.012): continue
            for m in ms:
                if not (1.095 <= m < 1.135): continue
                T = q-(m-MLAM)
                if not (Tlo <= T < Thi): continue
                s = da[(q, m)][0]; e = Ka[m]*da[(q, m)][1]
                if db: s -= db[(q, m)][0]; e -= Kb[m]*db[(q, m)][1]
                h = H.setdefault(round(q, 5), [0, 0]); h[0] += s; h[1] += e
        xs = sorted(H); y = [H[x][0]-H[x][1] for x in xs]; w = [1/max(H[x][0] + (2*abs(H[x][1]) if db else 0), 1) for x in xs]
        if db:  # variance of a difference of nested samples ~ SE_loose - SE_tight
            w = [1/max(H[x][0], 1) for x in xs]
        Tbar = 0.5*(Tlo+Thi)
        F = [[g(x+B5, shp), g(x-Tbar, shp), 1.0] for x in xs]
        A = [[sum(w[i]*F[i][j]*F[i][k] for i in range(len(xs))) for k in range(3)] for j in range(3)]
        bb = [sum(w[i]*F[i][j]*y[i] for i in range(len(xs))) for j in range(3)]
        p = solve(A, bb); C = inv(A)
        chi2 = sum(w[i]*(y[i]-sum(p[j]*F[i][j] for j in range(3)))**2 for i in range(len(xs)))
        key = '%s|T%.0f-%.0f' % (name, 1000*Tlo, 1000*Thi)
        res[key] = dict(x=xs, y=y, err=[1/math.sqrt(v) for v in w], A=p[0], Aerr=math.sqrt(C[0][0]), Cc=p[1], Cerr=math.sqrt(C[1][1]), c0=p[2], chi2=chi2, ndf=len(xs)-3)
        print('%-12s T %.0f-%.0f MeV: 5LHe peak at Q=-3.1: %+6.1f ± %5.1f (%+.1fσ) | peak at Q=T: %+6.1f ± %5.1f | const %+.2f/bin | chi2/ndf %.1f/%d' % (
            name, 1000*Tlo, 1000*Thi, p[0], math.sqrt(C[0][0]), p[0]/math.sqrt(C[0][0]), p[1], math.sqrt(C[1][1]), p[2], chi2, len(xs)-3))
        if Tlo == 0.0 and Thi == 0.003:
            print('     Q[MeV]:excess±err  ' + ' '.join('%+.1f:%+.0f±%.0f' % (1000*x, yy, ee) for x, yy, ee in zip(xs, y, res[key]['err']) if -8 <= 1000*x <= 6))
json.dump(res, open('%s/qlowT.json' % d0, 'w'))
