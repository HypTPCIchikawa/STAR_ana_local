"""Low-k* (k* < 0.10 GeV/c) Method 5 Lambda-mass fits: chi2 (Neyman, current "SQNR0") vs binned Poisson likelihood.

Writes data/lowk_<var>_<cut>_<group>_<SE|ME>_<bin>.{pts,fit}.tsv for drawing and lowk.json for the tables.
Variants (purity_model_study/fits/<var>):
  h2      current standard: gaus+pol2, window +-2, chi2 fit (raw pol2)
  fx_h1   improved: fixed-shape double gaus+pol2, window +-1, chi2 fit (raw pol2)
  Kh2/Kfx_h1  same chi2 fit with the pol2 centred at m_Lambda (closure / convergence check)
  Ch2/Cfx_h1  binned Poisson likelihood (option L, uses zero-count bins), pol2 centred at m_Lambda
"""
import json, math
from pathlib import Path
D = Path(__file__).resolve().parent
S = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study')
(D/'data').mkdir(exist_ok=True)
CUTS = ('tight', 'moderate', 'imp5')
GROUPS = ('c00_60', 'c00_10', 'c10_20', 'c20_60')
VARS = ('h2', 'Kh2', 'Ch2', 'fx_h1', 'Kfx_h1', 'Cfx_h1')
shape = {}
for line in (S/'shape_params.txt').read_text().splitlines():
    w = line.split()
    if w: shape[w[0]] = {k: float(v) for k, v in (x.split('=') for x in w[1:] if '=' in x) if k in ('s1', 's2', 'ratio')}


def model(var, cut, p):
    fx = 'fx' in var
    r, s2 = (shape[cut]['ratio'], shape[cut]['s2']) if fx else (0., 1.)
    sig = lambda x: p[0]*(math.exp(-0.5*((x-p[1])/p[2])**2) + r*math.exp(-0.5*((x-p[1])/s2)**2))
    bkg = lambda x: p[3] + p[4]*x + p[5]*x*x
    return sig, bkg


def load(var, cut):
    return json.loads((S/'fits'/var/cut/'all'/'purity_fit_review.json').read_text())


out = {}
fits = {(v, c): load(v, c) for v in VARS for c in CUTS}
edges = fits[('h2', 'tight')]['massEdges']; lo, hi = fits[('h2', 'tight')]['settings']['fitRange']
cen = [(edges[i]+edges[i+1])/2 for i in range(len(edges)-1)]
infit = [i for i in range(len(cen)) if lo-1e-9 <= edges[i] and edges[i+1] <= hi+1e-9]
pe = fits[('h2', 'tight')]['method5PurityEdges']
for v in VARS:
    for c in CUTS:
        for g in fits[(v, c)]['groups']:
            if g['id'] not in GROUPS: continue
            for m in ('SE', 'ME'):
                for k, r in enumerate(g['methods']['method5'][m][:2]):   # purity bins 0-0.05, 0.05-0.10
                    n = r['massCounts']; f = r['fit']; p = f['parameters']
                    sig, bkg = model(v, c, p)
                    zero = [cen[i] for i in infit if n[i] == 0]
                    # Pearson chi2 against the fitted expectation: the same yardstick for both fit options
                    # (bins where the fitted function is <= 0 are counted separately: Pearson is undefined there)
                    mus = [sig(cen[i])+bkg(cen[i]) for i in infit]
                    pear = sum((n[i]-mu)**2/mu for i, mu in zip(infit, mus) if mu > 0)
                    neg = [cen[i] for i, mu in zip(infit, mus) if mu <= 0]
                    full = r['full']
                    pur = None if full['background'] is None else 1-full['background']/full['windowNtot']
                    perr = None if full['backgroundVariance'] is None else math.sqrt(full['backgroundVariance'])/full['windowNtot']
                    key = '%s|%s|%s|%s|%d' % (v, c, g['id'], m, k)
                    out[key] = dict(ntot=sum(n[i] for i in infit), nmin=min(n[i] for i in infit), nzero=len(zero), zero=zero,
                                    nbins=len(infit), nneg=len(neg), neg=neg, bkgThr=bkg(lo+0.0005), ndf=f['ndf'], chi2=f['chi2'], pearson=pear, valid=f['numericallyValid'],
                                    status=f['status'], cov=f['covarianceStatus'], pur=pur, purerr=perr,
                                    win=[pe[r['windowFirstBin']-1], pe[r['windowLastBin']]], N=full['windowNtot'], B=full['background'],
                                    Berr=None if full['backgroundVariance'] is None else math.sqrt(full['backgroundVariance']))
                    if g['id'] == 'c00_60' or (g['id'] == 'c20_60' and m == 'SE'):
                        stem = D/'data'/('lowk_%s_%s_%s_%s_%d' % (v, c, g['id'], m, k))
                        with open(str(stem)+'.pts.tsv', 'w') as o:
                            o.write('# mass count err model pull zero\n')
                            for i in range(len(cen)):
                                if not (lo-0.006 <= cen[i] <= hi+0.006): continue
                                mu = sig(cen[i])+bkg(cen[i])
                                o.write('%.5f %g %g %g %g %d\n' % (cen[i], n[i], math.sqrt(max(n[i], 1)) if n[i] else 1.0,
                                                                    mu, (n[i]-mu)/math.sqrt(max(mu, 1e-9)), int(n[i] == 0 and lo <= cen[i] <= hi)))
                        with open(str(stem)+'.fit.tsv', 'w') as o:
                            o.write('# mass total background\n')
                            for j in range(701):
                                x = lo+(hi-lo)*j/700
                                o.write('%.6f %g %g\n' % (x, sig(x)+bkg(x), bkg(x)))
(D/'lowk.json').write_text(json.dumps(out, indent=0))
# ---- console summary
for v in ('h2', 'fx_h1'):
    for c in CUTS:
        for m in ('SE', 'ME'):
            for k in (0, 1):
                a, kk, b = (out['%s|%s|c00_60|%s|%d' % (x, c, m, k)] for x in (v, 'K'+v, 'C'+v))
                print('%-6s %-8s %s k%d N=%8d min=%6d zero=%d ndf chi2/L=%d/%d  pur chi2 %.2f±%.2f  Kchi2 %.2f±%.2f  L %.2f±%.2f  Pearson %.1f/%.1f/%.1f  neg %d/%d/%d  B(1.0805) %.1f/%.1f/%.1f' % (
                    v, c, m, k, a['ntot'], a['nmin'], a['nzero'], a['ndf'], b['ndf'], 100*a['pur'], 100*a['purerr'],
                    100*kk['pur'], 100*kk['purerr'], 100*b['pur'], 100*b['purerr'], a['pearson'], kk['pearson'], b['pearson'], a['nneg'], kk['nneg'], b['nneg'], a['bkgThr'], kk['bkgThr'], b['bkgThr']))
print('zero-count bins in fit range (k*<0.10 rows), all groups:')
for v in ('h2', 'fx_h1'):
    for g in GROUPS:
        z = [(c, m, k, out['%s|%s|%s|%s|%d' % (v, c, g, m, k)]['nzero'], out['%s|%s|%s|%s|%d' % (v, c, g, m, k)]['ndf'])
             for c in CUTS for m in ('SE', 'ME') for k in (0, 1) if out['%s|%s|%s|%s|%d' % (v, c, g, m, k)]['nzero']]
        mn = min(out['%s|%s|%s|SE|%d' % (v, c, g, k)]['nmin'] for c in CUTS for k in (0, 1))
        print('  %-6s %-7s SE min count %d  zero rows %s' % (v, g, mn, z))
print('LOWK_PASS')
