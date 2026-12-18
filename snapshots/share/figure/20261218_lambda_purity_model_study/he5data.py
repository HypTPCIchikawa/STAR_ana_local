"""Export the direct M(4He p pi-) check (he5/scan/full/qlowT.json, qgrid.json) for fig16 and table 12."""
import json, math
S = '../../../rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/he5/scan/full'
r = json.load(open(S + '/qlowT.json'))
shape = {'tight': (0.001038, 0.001996, 0.27482), 'imp5': (0.001032, 0.002015, 0.39580), 'moderate': (0.001044, 0.002027, 0.29297)}
def g(x, c):
    s1, s2, q = shape[c]; n = (s1+q*s2)*math.sqrt(2*math.pi)
    return (math.exp(-0.5*(x/s1)**2)+q*math.exp(-0.5*(x/s2)**2))/n*0.0005
out = {}
for nm, fn, shp in (('tight', 'tight', 'tight'), ('moderate', 'moderate', 'moderate'), ('imp5', 'imp5', 'imp5'), ('imp5\\tight', 'imp5_tight', 'imp5'), ('moderate\\tight', 'moderate_tight', 'moderate'), ('imp5\\moderate', 'imp5_moderate', 'imp5')):
    for T in ('0-3', '3-6', '0-6'):
        d = r['%s|T%s' % (nm, T)]; out['%s|%s' % (nm, T)] = [d['A'], d['Aerr'], d['Cc'], d['Cerr'], d['chi2'], d['ndf']]
    d = r['%s|T0-3' % nm]
    with open('data/qlowT_%s.tsv' % fn, 'w') as f:
        for x, y, e in zip(d['x'], d['y'], d['err']): f.write('%.2f %.3f %.3f\n' % (1e3*x, y, e))
    with open('data/qlowT_%s_fit.tsv' % fn, 'w') as f:
        for i in range(-1200, 1201, 5):
            x = i*1e-5; a = d['A']*g(x+0.00312, shp); f.write('%.2f %.3f %.3f\n' % (1e3*x, a+d['Cc']*g(x-0.0015, shp)+d['c0'], a))
json.dump(out, open('data/he5fit.json', 'w'), indent=1)
print(json.dumps(out))
