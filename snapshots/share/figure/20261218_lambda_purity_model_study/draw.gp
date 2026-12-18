set encoding utf8
set datafile missing 'NaN'
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
T='#2D5583'; M='#B75A1A'; I='#126D60'; G='#8A96A3'; R='#B03A2E'; P='#7D5BA6'
# ---- Fig 1: ME mass fit and pulls
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,4.6in
set output 'fig1_mass_fit.pdf'
set multiplot layout 2,2 margins .085,.985,.09,.95 spacing .09,.12
do for [c in "tight imp5"] {
  set xrange [1.08:1.15]; set xtics .01; set format x '%.2f'
  set logscale y; set format y '10^{%L}'; set format y '%.0e'
  set xlabel 'm(pπ−) [GeV/c²]'; set ylabel 'ME pairs / 1 MeV/c²'
  set title (c.'  ME, 0–60%, k* < 1 GeV/c') offset 0,-.4
  set key top left font ",8"
  plot 'data/resid_'.c.'.dat' u 1:2 w p pt 7 ps .35 lc rgb '#263A4E' t 'data', '' u 1:3 w l lw 1.3 lc rgb R t 'Gauss + pol2 (current)', '' u 1:4 w l lw 1.3 lc rgb I t '2 Gauss + pol2'
  unset logscale y; set format y '%g'
  set ylabel '(data − fit) / σ'; set title (c.'  pulls') offset 0,-.4
  plot 0 w l dt 2 lc rgb '#788899' notitle, 'data/resid_'.c.'.dat' u 1:5 w lp pt 7 ps .35 lw 1 lc rgb R t 'Gauss + pol2', '' u 1:6 w lp pt 7 ps .35 lw 1 lc rgb I t '2 Gauss + pol2'
}
unset multiplot
# ---- Fig 2: centrality composition
set output 'fig2_centrality.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,4.4in
set multiplot layout 2,2 margins .085,.985,.09,.95 spacing .09,.13
set xrange [1.5:8.5]; set xtics 1; set format x '%g'; set xlabel 'centrality bin (8 = most central)'
do for [c in "tight imp5"] {
  set yrange [*:*]; set logscale y; set ylabel 'fraction of signal-window pairs'; set title (c.'  k* < 0.1 GeV/c: centrality mix') offset 0,-.4
  set key top left font ",8"
  plot 'data/cent_'.c.'.tsv' u ($1-.08):2 w p pt 7 ps .6 lc rgb T t 'SE', '' u ($1+.08):3 w p pt 6 ps .6 lc rgb R t 'ME'
  unset logscale y; set ylabel 'sidebands / signal window'; set title (c.'  background-to-window ratio') offset 0,-.4
  plot 'data/cent_'.c.'.tsv' u ($1-.12):4 w p pt 7 ps .6 lc rgb T t 'SE, k*<0.1', '' u ($1-.04):5 w p pt 6 ps .6 lc rgb R t 'ME, k*<0.1', \
       '' u ($1+.04):8 w p pt 5 ps .5 lc rgb '#6E9BC5' t 'SE, 0.4–0.5', '' u ($1+.12):9 w p pt 4 ps .5 lc rgb '#D89A86' t 'ME, 0.4–0.5'
}
unset multiplot
set xrange [*:*]; set yrange [*:*]
# ---- Fig 3: SE vs ME purity, current vs improved
set output 'fig3_purity_models.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,5.0in
set multiplot layout 2,2 margins .085,.985,.08,.955 spacing .09,.11
set xrange [0:.5]; set xtics .1; set format x '%.1f'; set xlabel 'k* [GeV/c]'
do for [c in "tight imp5"] {
  set ylabel 'Λ purity (%)'; set title (c.'  0–60%: SE (points) and ME (lines)') offset 0,-.4
  set key bottom right font ",8"; set yrange [*:*]
  plot 'data/pur_h2_'.c.'.tsv' u ($1-.004):2:3 w yerrorbars pt 7 ps .5 lc rgb R t 'SE, Gauss, ±2 (current)', '' u 1:4 w l lw 1.4 lc rgb R t 'ME, Gauss, ±2', \
       'data/pur_fx_h2_'.c.'.tsv' u 1:2:3 w yerrorbars pt 5 ps .45 lc rgb P t 'SE, fixed 2 Gauss, ±2', '' u 1:4 w l lw 1.4 dt 2 lc rgb P t 'ME, fixed 2 Gauss, ±2', \
       'data/pur_fx_h1_'.c.'.tsv' u ($1+.004):2:3 w yerrorbars pt 9 ps .55 lc rgb I t 'SE, fixed 2 Gauss, ±1', '' u 1:4 w l lw 1.4 dt 3 lc rgb I t 'ME, fixed 2 Gauss, ±1'
  set ylabel 'SE − ME (percentage points)'; set title (c.'  SE − ME') offset 0,-.4; unset key
  plot 0 w l dt 2 lc rgb '#788899', 'data/pur_h2_'.c.'.tsv' u ($1-.004):5:6 w yerrorbars pt 7 ps .5 lc rgb R, 'data/pur_fx_h2_'.c.'.tsv' u 1:5:6 w yerrorbars pt 5 ps .45 lc rgb P, 'data/pur_fx_h1_'.c.'.tsv' u ($1+.004):5:6 w yerrorbars pt 9 ps .55 lc rgb I
}
unset multiplot
# ---- Fig 4: smoothing width
set output 'fig4_smoothing.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,2.8in
set multiplot layout 1,2 margins .085,.985,.15,.9 spacing .09,.1
set xrange [0:.3]; set xtics .05; set format x '%.2f'
set ylabel 'Imp5 SE purity (%)'; set title 'Imp5 SE purity vs window (fixed 2 Gauss)' offset 0,-.4; set key bottom right font ",8"; set yrange [*:*]
plot 'data/pur_fx_h2_imp5.tsv' u ($1-.004):2:3 w yerrorbars pt 7 ps .5 lc rgb R t '±2 bins', 'data/pur_fx_h1_imp5.tsv' u 1:2:3 w yerrorbars pt 9 ps .55 lc rgb I t '±1 bin', 'data/pur_fx_h0_imp5.tsv' u ($1+.004):2:3 w yerrorbars pt 5 ps .45 lc rgb G t 'no smoothing', 'data/pur_fx_h1_imp5.tsv' u 1:4 w l lw 1.2 dt 2 lc rgb '#4B6074' t 'ME (±1)'
set ylabel 'Imp5 Method 5 CF statistical error'; set title 'CF error vs window' offset 0,-.4
set logscale y; set yrange [0.005:0.3]; set format y '%g'
plot 'data/cf_h2_imp5.tsv' u ($2-.003):4 w lp pt 7 ps .45 lc rgb R t 'Gauss, ±2 (current)', 'data/cf_fx_h1_imp5.tsv' u 2:4 w lp pt 9 ps .5 lc rgb I t 'fixed 2 Gauss, ±1', 'data/cf_h0_imp5.tsv' u ($2+.003):4 w lp pt 5 ps .45 lc rgb G t 'Gauss, no smoothing', 'data/cf_fx_h0_imp5.tsv' u ($2+.003):4 w lp pt 4 ps .45 lc rgb '#556270' t 'fixed 2 Gauss, no smoothing'
unset multiplot
unset logscale y
# ---- Fig 5: Method 5 CF for the three cuts
set output 'fig5_cf.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,2.9in
set multiplot layout 1,2 margins .07,.985,.15,.9 spacing .07,.1
set xrange [0:.3]; set yrange [*:*]; set ylabel 'C(k*)'; set key top right font ",8"
set title 'Method 5, Gauss ±2 (current)' offset 0,-.4
plot 1 w l dt 2 lc rgb '#788899' notitle, 'data/cf_h2_tight.tsv' u ($2-.002):3:4 w yerrorbars pt 7 ps .5 lc rgb T t 'tight', 'data/cf_h2_moderate.tsv' u 2:3:4 w yerrorbars pt 5 ps .5 lc rgb M t 'moderate', 'data/cf_h2_imp5.tsv' u ($2+.002):3:4 w yerrorbars pt 9 ps .55 lc rgb I t 'Imp5'
set title 'Method 5, fixed 2 Gauss ±1 (improved)' offset 0,-.4
plot 1 w l dt 2 lc rgb '#788899' notitle, 'data/cf_fx_h1_tight.tsv' u ($2-.002):3:4 w yerrorbars pt 7 ps .5 lc rgb T t 'tight', 'data/cf_fx_h1_moderate.tsv' u 2:3:4 w yerrorbars pt 5 ps .5 lc rgb M t 'moderate', 'data/cf_fx_h1_imp5.tsv' u ($2+.002):3:4 w yerrorbars pt 9 ps .55 lc rgb I t 'Imp5'
unset multiplot
# ---- Fig 6: cut shift with period jackknife
set output 'fig6_delta.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,3.0in
set multiplot layout 1,2 margins .085,.985,.15,.9 spacing .09,.1
set xrange [0:.3]; set yrange [*:*]; set ylabel 'C − C(tight)'; set key top right font ",8"
set title 'Imp5 − tight (period jackknife errors)' offset 0,-.4
set yrange [-0.25:0.4]
plot 0 w l dt 2 lc rgb '#788899' notitle, 'data/delta_imp5.tsv' u ($1-.0045):2:3 w yerrorbars pt 7 ps .45 lc rgb G t 'Method 6', '' u ($1-.0015):4:5 w yerrorbars pt 5 ps .45 lc rgb R t 'Method 5, Gauss ±2', '' u ($1+.0015):6:7 w yerrorbars pt 9 ps .55 lc rgb I t 'Method 5, fixed 2 Gauss ±1', \
     'data/delta_sideband_imp5.tsv' u ($1+.0045):3:4 w yerrorbars pt 4 ps .5 lc rgb P t 'sideband subtraction'
set title 'moderate − tight' offset 0,-.4
set yrange [-0.25:0.25]
plot 0 w l dt 2 lc rgb '#788899' notitle, 'data/delta_moderate.tsv' u ($1-.003):2:3 w yerrorbars pt 7 ps .45 lc rgb G t 'Method 6', '' u 1:4:5 w yerrorbars pt 5 ps .45 lc rgb R t 'Method 5, Gauss ±2', '' u ($1+.003):6:7 w yerrorbars pt 9 ps .55 lc rgb I t 'Method 5, fixed 2 Gauss ±1'
unset multiplot
# ---- Fig 7: sideband CF
set output 'fig7_sideband.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,2.8in
set xrange [0:.3]; set yrange [*:*]; set ylabel 'C(k*)'; set key top right font ",8"; unset title
plot 1 w l dt 2 lc rgb '#788899' notitle, 'data/sideband_cf_imp5.tsv' u 1:2 w lp pt 9 ps .55 lc rgb I t 'Imp5 signal window 1.107–1.125', '' u 1:3:4 w yerrorbars pt 5 ps .5 lc rgb R t 'low-mass sideband 1.080–1.100', '' u 1:3 w l lc rgb R notitle, '' u 1:5:6 w yerrorbars pt 7 ps .5 lc rgb P t 'high-mass sideband 1.132–1.150', '' u 1:5 w l lc rgb P notitle
unset output
