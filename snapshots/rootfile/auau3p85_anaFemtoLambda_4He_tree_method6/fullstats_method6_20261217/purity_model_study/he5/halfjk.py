import json, math, statistics, glob
A = json.load(open('halfcf_Tfx_h1_all.json'))
profs = sorted(glob.glob('halfcf_Tfx_h1_omit_period_*.json')); J = [json.load(open(p)) for p in profs]; N = len(J)
def jk(f):
    xs = [x for x in (f(j) for j in J) if x is not None]; n = len(xs); mu = statistics.mean(xs)
    return math.sqrt((N-1)/n*sum((x-mu)**2 for x in xs)), n
g = lambda D, c, h, b: D['%s|%s|%d' % (c, h, b)][0] if D.get('%s|%s|%d' % (c, h, b)) else None
out = {}
print('== Tfx_h1 0-60%%: CF per Lambda-mass half, period jackknife (N=%d)' % N)
for b in (1, 2, 3):
    for h in ('low', 'high', 'full'):
        row = 'k* %.2f-%.2f %-4s ' % (0.05*(b-1), 0.05*b, h)
        for c in ('tight', 'moderate', 'imp5'):
            e, n = jk(lambda D: g(D, c, h, b)); out['%s|%s|%d' % (c, h, b)] = (g(A, c, h, b), e)
            row += ' %s %.3f±%.3f' % (c, g(A, c, h, b), e)
        for c in ('moderate', 'imp5'):
            def d(D):
                x, y = g(D, c, h, b), g(D, 'tight', h, b)
                return None if x is None or y is None else x-y
            e, n = jk(d); out['%s-tight|%s|%d' % (c, h, b)] = (d(A), e)
            row += ' | %s-tight %+.3f±%.3f (%+.1fσ)' % (c, d(A), e, d(A)/e)
        def lh(D):
            x, y = g(D, 'imp5', 'low', b), g(D, 'imp5', 'high', b)
            return None if x is None or y is None else x-y
        print(row)
    e, n = jk(lh); out['imp5 low-high|%d' % b] = (lh(A), e)
    for c in ('tight', 'moderate', 'imp5'):
        def lhc(D, c=c):
            x, y = g(D, c, 'low', b), g(D, c, 'high', b)
            return None if x is None or y is None else x-y
        e, n = jk(lhc); out['%s low-high|%d' % (c, b)] = (lhc(A), e)
        print('     %s low-high %+.3f±%.3f (%+.1fσ)%s' % (c, lhc(A), e, lhc(A)/e, '' if n == N else ' n=%d' % n))
json.dump(out, open('halfcf_jk_Tfx_h1.json', 'w'), indent=0)
