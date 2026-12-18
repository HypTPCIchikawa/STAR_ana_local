"""Signal (double-Gauss) yields of the SE Lambda-mass fits for k* in [0,0.05), [0,0.10), [0,0.20) GeV/c.
Fits: Tfx_h0/h1/h3 (Poisson likelihood, threshold background, ME-fixed double-Gauss shape); the first Method 5
purity bin with sliding half width 0/1/3 is exactly the window [0, 0.05*(1+h)).
S_gauss = integral of the double Gaussian (all masses) = p0*sqrt(2pi)*(s1+ratio*s2)/binWidth, error from var(p0).
S_win = N_win - B_win in the signal window 1.107-1.125 GeV/c^2 (Method 5 definition)."""
import json, math, sys
from pathlib import Path
S = Path(__file__).resolve().parent
shape = {l.split()[0]: {k: float(v) for k, v in (x.split('=') for x in l.split()[1:])} for l in (S/'thr_shape_params.txt').read_text().splitlines() if l.strip()}
out = {}
for c in ('tight', 'moderate', 'imp5'):
    for h, lab in ((0, '0-0.05'), (1, '0-0.10'), (3, '0-0.20')):
        d = json.loads((S/'fits'/('Tfx_h%d' % h)/c/'all'/'purity_fit_review.json').read_text())
        bw = d['massEdges'][1]-d['massEdges'][0]
        for g in d['groups']:
            if g['id'] not in ('c00_80', 'c00_60'): continue
            for m in ('SE', 'ME'):
                r = g['methods']['method5'][m][0]
                assert abs(d['method5PurityEdges'][r['windowFirstBin']-1]) < 1e-9 and abs(d['method5PurityEdges'][r['windowLastBin']]-0.05*(1+h)) < 1e-9
                f = r['fit']; p = f['parameters']; k = math.sqrt(2*math.pi)*(shape[c]['s1']+shape[c]['ratio']*shape[c]['s2'])/bw
                sg, sge = p[0]*k, math.sqrt(f['covariance'][0][0])*k
                full = r['full']; N, B = full['windowNtot'], full['background']; Be = math.sqrt(full['backgroundVariance'])
                out['%s|%s|%s|%s' % (c, lab, g['id'], m)] = dict(Sg=sg, Sge=sge, N=N, B=B, Be=Be, Sw=N-B, Swe=math.sqrt(N+Be**2), P=1-B/N,
                    Pe=math.sqrt((B/N**2)**2*N+(Be/N)**2), valid=f['numericallyValid'], ndf=f['ndf'], chi2=f['chi2'])
json.dump(out, open(S/'yields.json', 'w'), indent=0)
for grp in ('c00_80', 'c00_60'):
    print('==', grp, 'SE')
    for lab in ('0-0.05', '0-0.10', '0-0.20'):
        for c in ('tight', 'moderate', 'imp5'):
            x = out['%s|%s|%s|SE' % (c, lab, grp)]
            print('  k* %-7s %-8s S_gauss %8.1f ± %5.1f   S_win %8.1f ± %5.1f   B_win %8.1f   N_win %7d  purity %.3f  valid %s' % (lab, c, x['Sg'], x['Sge'], x['Sw'], x['Swe'], x['B'], x['N'], x['P'], x['valid']))
