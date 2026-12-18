"""Draw the low-k* Method 5 mass fits (chi2 vs Poisson likelihood) from lowk.py output; writes draw_lowk.gp and runs gnuplot."""
import json, subprocess
from pathlib import Path
D = Path(__file__).resolve().parent
L = json.loads((D/'lowk.json').read_text())
R = '#B03A2E'; B = '#2D5583'; K = '#263A4E'
KS = ('0–0.05', '0.05–0.10')
g = ['set encoding utf8', "set border 3 lc rgb '#526477' lw 0.7", "set grid ytics lc rgb '#E1E7ED'",
     "set tics out nomirror scale 0.35 textcolor rgb '#263A4E'", "set datafile commentschars '#'"]


def info(v, c, grp, m, k):
    a, b = L['%s|%s|%s|%s|%d' % (v, c, grp, m, k)], L['%s|%s|%s|%s|%d' % ('C'+v, c, grp, m, k)]
    return a, b


def panel(v, c, grp, m, k, x0, y0, w, h, pull=True, ph=0.085, xlab=True):
    a, b = info(v, c, grp, m, k)
    f = 'data/lowk_%s_%s_%s_%s_%d' % (v, c, grp, m, k)
    fc = 'data/lowk_C%s_%s_%s_%s_%d' % (v, c, grp, m, k)
    bot = y0 + (.05 if (pull or xlab) else .02)          # bottom of the lowest drawn frame
    split = bot + ph if pull else bot                     # main frame starts here
    g.append("set lmargin at screen %.4f; set rmargin at screen %.4f; set bmargin at screen %.4f; set tmargin at screen %.4f" %
             (x0 + .075, x0 + w - .012, split, y0 + h - .035))
    g.append("set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x %s" % ("''" if pull or not xlab else "'%.2f'"))
    g.append("unset xlabel" if pull or not xlab else "set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8")
    # log scale so that both the peak and the low-count threshold region are visible; zero-count bins sit on the floor
    floor = 0.25 if a['nmin'] < 3 else 0.3*a['nmin']
    g.append("set logscale y; set yrange [%g:*]; set format y '%%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0" % floor)
    win = '%.2f–%.2f' % tuple(a['win'])
    cent = '%d–%d%%' % (int(grp[1:3]), int(grp[4:6]))
    g.append("set title '%s  %s  %s   k* %s GeV/c' offset 0,-.75 font ',8'" % (c, m, cent, KS[k]))
    lab = ('fit window k* %s GeV/c\\nN(fit range) = %d,  zero-count bins: %d\\nχ² fit: ndf %d, purity %.2f±%.2f%%\\nlikelihood: ndf %d, purity %.2f±%.2f%%'
           % (win, a['ntot'], a['nzero'], a['ndf'], 100*a['pur'], 100*a['purerr'], b['ndf'], 100*b['pur'], 100*b['purerr']))
    g.append("set label 1 \"%s\" at graph .02,.95 left front font ',7' tc rgb '%s'" % (lab, K))
    g.append("set key at graph .99,.97 right top font ',7' samplen 2 spacing .85")
    g.append("plot '%s.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '%s' t 'data', '' u 1:($6>0?%g:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', "
             "'%s.fit.tsv' u 1:2 w l lw 1.2 lc rgb '%s' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '%s' notitle, "
             "'%s.fit.tsv' u 1:2 w l lw 1.2 lc rgb '%s' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '%s' notitle"
             % (f, K, floor*1.25, f, R, R, fc, B, B))
    g.append('unset label 1; unset title; unset logscale y')
    if pull:
        g.append("set lmargin at screen %.4f; set rmargin at screen %.4f; set bmargin at screen %.4f; set tmargin at screen %.4f" %
                 (x0 + .075, x0 + w - .012, bot, split))
        g.append("set format x '%%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange %s; set ytics %s; set ylabel 'pull' offset 1.8,0; unset key"
                 % (('[-4.5:4.5]', '2') if m == 'SE' else ('[-25:25]', '10')))
        g.append("plot 0 w l dt 2 lc rgb '#788899', '%s.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '%s', '%s.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '%s'"
                 % (f, R, fc, B))
        g.append('set ytics autofreq')


def figure(name, panels, H, cols=2):
    g.append("set term pdfcairo noenhanced color font 'DejaVu Sans,8' size 7.08in,%.2fin" % H)
    g.append("set output '%s'" % name)
    g.append('set multiplot')
    for p in panels: panel(**p)
    g.append('unset multiplot')


# Figures 8-10: improved Method 5 (fixed double Gauss, +-1), 0-60%, SE and ME, each cut
for i, c in enumerate(('tight', 'moderate', 'imp5')):
    P = []
    for k in (0, 1):
        for j, m in enumerate(('SE', 'ME')):
            P.append(dict(v='fx_h1', c=c, grp='c00_60', m=m, k=k, x0=.5*j, y0=.5*(1-k), w=.5, h=.5))
    figure('fig%d_lowk_%s.pdf' % (8+i, c), P, 6.4)
# Figure 11: current standard (Gauss, +-2), SE, 0-60%; Figure 12: improved, SE, 20-60% (lowest statistics)
for name, v, grp in (('fig11_lowk_current.pdf', 'h2', 'c00_60'), ('fig12_lowk_c20_60.pdf', 'fx_h1', 'c20_60')):
    P = []
    for i, c in enumerate(('tight', 'moderate', 'imp5')):
        for k in (0, 1):
            P.append(dict(v=v, c=c, grp=grp, m='SE', k=k, x0=.5*k, y0=(2-i)/3, w=.5, h=1/3, pull=False, xlab=(i == 2)))
    figure(name, P, 7.6)
(D/'draw_lowk.gp').write_text('\n'.join(g) + '\n')
subprocess.run(['gnuplot', 'draw_lowk.gp'], cwd=D, check=True)
print('DRAW_LOWK_PASS')
