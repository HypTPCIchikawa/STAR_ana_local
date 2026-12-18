"""Compare fit variants: fit quality, SE/ME Method-5 purity, and Method-5 CF (0-60%)."""
import json, sys, statistics
from pathlib import Path
REPO = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer')
sys.path.insert(0, str(REPO/'star_local/snapshots/tools/kfparticle_summary'))
from method6_statistics import analyze_group
import yaml
S = Path(__file__).resolve().parent
setup = yaml.safe_load((REPO/'star_local/scripts/lambda_he4_method6/method6_settings.yaml').read_text())
V = sys.argv[1:] or ['h2', 'h1', 'dg_h2', 'dg_h1']
res = {}
for v in V:
    for c in ('tight', 'moderate', 'imp5'):
        fits = json.loads((S/'fits'/v/c/'all/purity_fit_review.json').read_text())
        g = [x for x in fits['groups'] if x['id'] == 'c00_60'][0]
        r = analyze_group(g, fits['settings'], setup['base']['normalization'], setup['base']['plot_x_range'], setup['comparison_range'])
        m5 = g['methods']['method5']
        q = {s: [x['fit']['chi2']/x['fit']['ndf'] for x in m5[s][:10] if x['fit'].get('ndf')] for s in ('SE', 'ME')}
        bad = sum(not x['full']['valid'] for s in ('SE', 'ME') for x in m5[s])
        res[(v, c)] = dict(pur=r['methods']['method5']['purity'], cf=r['methods']['method5']['points'], icf=r['methods']['method5']['integrated']['cf'],
                           chi=q, bad=bad)
json.dump({'%s|%s' % k: v for k, v in res.items()}, open(S/('summary_%s.json' % '_'.join(V)), 'w'))
f = lambda p: '   -   ' if p is None else '%.2f±%.2f' % (100*p['value'], 100*p['error'])
for v in V:
    print('=================', v)
    for c in ('tight', 'moderate', 'imp5'):
        x = res[(v, c)]
        print(' %-8s chi2/ndf (k*<0.5) SE median %.1f  ME median %.1f  invalid rows %d' % (c, statistics.median(x['chi']['SE']), statistics.median(x['chi']['ME']), x['bad']))
        p = x['pur']
        print('    purity SE/ME [%%]: ' + '  '.join('%.2f: %s / %s' % (p['edges'][i], f(p['SE'][i]), f(p['ME'][i])) for i in (0, 1, 2, 8)))
    for c in ('moderate', 'imp5'):
        a, t = res[(v, c)], res[(v, 'tight')]
        print('   Method5 CF %s - tight: ' % c + '  '.join('%.2f: %+.3f' % (a['cf'][i]['low'], a['cf'][i]['cf']['value'] - t['cf'][i]['cf']['value']) for i in range(1, 6) if a['cf'][i]['cf'] and t['cf'][i]['cf']) +
              ('   int %+.4f' % (a['icf']['value'] - t['icf']['value']) if a['icf'] and t['icf'] else '   int n/a'))
    if res[(v,'tight')]['cf'][2]['cf'] and res[(v,'imp5')]['cf'][2]['cf']: print('   Method5 CF values (tight / imp5) 0.04-0.06: %.3f±%.3f / %.3f±%.3f' % (res[(v,'tight')]['cf'][2]['cf']['value'], res[(v,'tight')]['cf'][2]['cf']['error'], res[(v,'imp5')]['cf'][2]['cf']['value'], res[(v,'imp5')]['cf'][2]['cf']['error']))
