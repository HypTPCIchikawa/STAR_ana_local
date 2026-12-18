"""Collect all numbers for the 2026-12-18 purity-model study report into data/ (TSV for gnuplot) and numbers.json."""
import json, sys, math, statistics, runpy, io, contextlib, collections, os
from pathlib import Path
REPO = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer')
sys.path.insert(0, str(REPO/'star_local/snapshots/tools/kfparticle_summary'))
from method6_statistics import analyze_group
import yaml
F = REPO/'rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217'
S = F/'purity_model_study'; I = F/'imp5_shift_study'
D = Path(__file__).resolve().parent/'data'
setup = yaml.safe_load((REPO/'star_local/scripts/lambda_he4_method6/method6_settings.yaml').read_text())
CUTS = ('tight', 'moderate', 'imp5'); VARS = ('h2', 'h1', 'h0', 'fx_h2', 'fx_h1', 'fx_h0')
num = {}
def nan(x): return 'NaN' if x is None else repr(x)
# 1. purities and Method-5 CF per variant (all periods)
for v in VARS:
    for c in CUTS:
        f = json.loads((S/'fits'/v/c/'all/purity_fit_review.json').read_text()); g = [x for x in f['groups'] if x['id'] == 'c00_60'][0]
        m = analyze_group(g, f['settings'], setup['base']['normalization'], setup['base']['plot_x_range'], setup['comparison_range'])['methods']
        p = m['method5']['purity']; e = p['edges']
        chi = {s: [x['fit']['chi2']/x['fit']['ndf'] for x in g['methods']['method5'][s][:10] if x['fit'].get('ndf')] for s in ('SE', 'ME')}
        num['%s|%s' % (v, c)] = dict(chi2ndfSE=statistics.median(chi['SE']), chi2ndfME=statistics.median(chi['ME']),
            purSE=[x and x['value'] for x in p['SE'][:10]], purSEerr=[x and x['error'] for x in p['SE'][:10]], purME=[x and x['value'] for x in p['ME'][:10]],
            cf=[q['cf'] and q['cf']['value'] for q in m['method5']['points'][:15]], cferr=[q['cf'] and q['cf']['error'] for q in m['method5']['points'][:15]])
        with open(D/('pur_%s_%s.tsv' % (v, c)), 'w') as o:
            for i in range(10):
                se, me = p['SE'][i], p['ME'][i]
                o.write('\t'.join([repr((e[i]+e[i+1])/2), nan(se and 100*se['value']), nan(se and 100*se['error']), nan(me and 100*me['value']),
                                   nan(se and me and 100*(se['value']-me['value'])), nan(se and me and 100*math.hypot(se['error'], me['error']))]) + '\n')
        with open(D/('cf_%s_%s.tsv' % (v, c)), 'w') as o:
            for q in m['method5']['points'][:15]:
                o.write('%r\t%r\t%s\t%s\n' % (q['low'], (q['low']+q['high'])/2, nan(q['cf'] and q['cf']['value']), nan(q['cf'] and q['cf']['error'])))
# 2. jackknife differences (cut - tight): Method 6, Method 5 original (h2), Method 5 fx_h1
mc = json.loads((I/'method_compare.json').read_text())
profs = ['all'] + sorted(k for k in mc['tight'] if k != 'all')
def jk(get):
    ds = [get(p) for p in profs[1:]]; n = len(ds); mu = statistics.mean(ds)
    return get('all'), math.sqrt((n-1)/n*sum((x-mu)**2 for x in ds))
fx = json.loads((S/'jackknife_fx_h1.json').read_text())
rows = collections.defaultdict(dict)
for c in ('moderate', 'imp5'):
    for i in range(15):
        k = 0.02*i+0.01
        for meth, key in (('method6', 'm6'), ('method5', 'm5h2')):
            try: rows[(c, i)][key] = jk(lambda p: mc[c][p][meth]['points'][i]['value'] - mc['tight'][p][meth]['points'][i]['value'])
            except (TypeError, KeyError): rows[(c, i)][key] = (None, None)
        rows[(c, i)]['m5fx'] = tuple(fx['method5|%s|%d' % (c, i)])
    for meth, key in (('method6', 'm6'), ('method5', 'm5h2')):
        rows[(c, 'int')][key] = jk(lambda p: mc[c][p][meth]['integrated']['value'] - mc['tight'][p][meth]['integrated']['value'])
    rows[(c, 'int')]['m5fx'] = tuple(fx['method5|%s|15' % c])
    with open(D/('delta_%s.tsv' % c), 'w') as o:
        for i in range(15):
            r = rows[(c, i)]
            o.write('\t'.join([repr(0.02*i+0.01)] + [nan(x) for key in ('m6', 'm5h2', 'm5fx') for x in r[key]]) + '\n')
num['delta'] = {'%s|%s' % k: v for k, v in rows.items()}
# 3. sideband subtraction with jackknife (from the imp5 shift study)
os.chdir(I)
with contextlib.redirect_stdout(io.StringIO()):
    g = runpy.run_path(str(I/'sideband_jackknife.py'))
sb = {}
with open(D/'delta_sideband_imp5.tsv', 'w') as o:
    for kb in g['KB'][:-1]:
        d = g['full']['imp5'][kb]['sub'] - g['full']['tight'][kb]['sub']
        e = g['jkerr']([a[kb]['sub'] - b[kb]['sub'] for a, b in zip(g['jk']['imp5'], g['jk']['tight'])])
        sb['%.2f-%.2f' % kb] = (d, e); o.write('%r\t%r\t%r\t%r\t%r\n' % ((kb[0]+kb[1])/2, (kb[1]-kb[0])/2, d, e, 0))
    kb = g['KB'][-1]
    sb['int'] = (g['full']['imp5'][kb]['sub'] - g['full']['tight'][kb]['sub'], g['jkerr']([a[kb]['sub'] - b[kb]['sub'] for a, b in zip(g['jk']['imp5'], g['jk']['tight'])]))
    with open(D/'sideband_cf_imp5.tsv', 'w') as o2:
        for kb in g['KB'][:-1]:
            fi = g['full']['imp5'][kb]
            o2.write('%r\t%r\t%r\t%r\t%r\t%r\n' % ((kb[0]+kb[1])/2, fi['win'], fi['lowSB'], g['jkerr']([a[kb]['lowSB'] for a in g['jk']['imp5']]), fi['highSB'], g['jkerr']([a[kb]['highSB'] for a in g['jk']['imp5']])))
num['sideband'] = sb
os.chdir(D.parent)
# 4. centrality composition
cc = {}
for c in ('tight', 'imp5'):
    d = collections.defaultdict(float)
    for l in open(S/('centcomp_%s.txt' % c)):
        _, cb, side, k, mm, val = l.split(); d[(int(cb), side, k, mm)] = float(val)
    with open(D/('cent_%s.tsv' % c), 'w') as o:
        for cb in range(2, 9):
            row = [cb]
            for k in ('0.0-0.1', '0.4-0.5'):
                for side in ('SE', 'ME'):
                    tot = sum(d[(x, side, k, 'win')] for x in range(2, 9))
                    row.append(d[(cb, side, k, 'win')]/tot)
                for side in ('SE', 'ME'):
                    w = d[(cb, side, k, 'win')]
                    row.append((d[(cb, side, k, 'lowSB')] + d[(cb, side, k, 'highSB')])/w if w > 0 else float('nan'))
            o.write('\t'.join(repr(x) for x in row) + '\n')
    cc[c] = {'%d|%s|%s|%s' % k: v for k, v in d.items()}
num['centcomp'] = cc
# 5. shape template
num['shape'] = open(S/'shape_params.txt').read()
(D.parent/'numbers.json').write_text(json.dumps(num, indent=1))
print('COLLECT_PASS')
