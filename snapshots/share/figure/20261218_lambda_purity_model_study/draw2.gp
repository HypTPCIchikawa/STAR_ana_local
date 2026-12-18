set encoding utf8
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
T='#2D5583'; M='#B75A1A'; I='#126D60'; G='#8A96A3'; R='#B03A2E'; P='#7D5BA6'
# ---- Fig 13: ME mass fit near threshold, pol2 vs threshold background
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,3.0in
set output 'fig13_threshold_bg.pdf'
set multiplot layout 1,3 margins .07,.99,.15,.9 spacing .06,.1
do for [c in "tight moderate imp5"] {
  set xrange [1.08:1.15]; set xtics .02; set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]'
  set yrange [-130:130]; set ylabel '(data − fit) / σ   (ME, 0–60%, k* < 1)'
  set title c offset 0,-.5; set key bottom right font ",8"
  plot 0 w l dt 2 lc rgb '#788899' notitle, 'data/thrresid_'.c.'.dat' u 1:5 w lp pt 7 ps .3 lw 1 lc rgb R t 'pol2', '' u 1:6 w lp pt 7 ps .3 lw 1 lc rgb I t 'threshold × pol2'
}
unset multiplot
# ---- Fig 14: CF from each half of the Lambda mass window
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,3.0in
set output 'fig14_half_cf.pdf'
set multiplot layout 1,3 margins .07,.99,.15,.9 spacing .06,.1
set xrange [0:0.15]; set xtics 0.05; set format x '%.2f'; set xlabel 'k* [GeV/c]'; set yrange [0.6:1.25]; set ylabel 'C(k*)  (Method 5, 0–60%)'
set key bottom right font ",8"
set title 'tight' offset 0,-.5
plot 1 w l dt 2 lc rgb '#788899' notitle, 'data/halfcf.tsv' u ($1-.004):2:3 w e pt 7 ps .5 lc rgb M t 'low half 1.107–1.116', '' u ($1+.004):4:5 w e pt 5 ps .5 lc rgb T t 'high half 1.116–1.125'
set title 'moderate'
plot 1 w l dt 2 lc rgb '#788899' notitle, 'data/halfcf.tsv' u ($1-.004):6:7 w e pt 7 ps .5 lc rgb M t 'low half', '' u ($1+.004):8:9 w e pt 5 ps .5 lc rgb T t 'high half'
set title 'Imp5'
plot 1 w l dt 2 lc rgb '#788899' notitle, 'data/halfcf.tsv' u ($1-.004):10:11 w e pt 7 ps .5 lc rgb M t 'low half', '' u ($1+.004):12:13 w e pt 5 ps .5 lc rgb T t 'high half', '' u 1:4 w l dt 3 lc rgb G t 'tight high half'
unset multiplot
# ---- Fig 15: excess SE - E vs mass in k* slices, with the 5LHe ridge position
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,3.0in
set output 'fig15_ridge.pdf'
set multiplot layout 1,3 margins .07,.99,.15,.9 spacing .06,.1
set xrange [1.08:1.128]; set xtics .01; set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]'; set yrange [*:*]; set ylabel 'SE − expected  (pairs / 3 MeV/c²)'
set key top left font ",8"
do for [k in "0.00 0.04 0.08"] {
  f='data/excess_k'.k.'.tsv'
  r=real(system("head -1 ".f." | awk '{print $NF}'"))
  set arrow 1 from r, graph 0 to r, graph 1 nohead dt 2 lw 1.2 lc rgb P front
  set arrow 2 from 1.11568, graph 0 to 1.11568, graph 1 nohead dt 3 lw 1 lc rgb G front
  set title (sprintf('k* %s–%.2f GeV/c', k, real(k)+0.04)) offset 0,-.5
  plot 0 w l dt 2 lc rgb '#788899' notitle, f u ($1-.0004):4:5 w e pt 7 ps .45 lc rgb M t 'Imp5 \ tight', f u ($1+.0004):2:3 w e pt 5 ps .45 lc rgb T t 'tight', \
       NaN w l dt 2 lw 1.2 lc rgb P t '⁵ΛHe → ⁴He p π− (predicted)', NaN w l dt 3 lc rgb G t 'm(Λ)'
}
unset multiplot
# ---- Fig 16: direct M(4He p pi-) check, Q spectrum of the excess at T = Q-(m-mL) in 0-3 MeV
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,5.4in
set output 'fig16_he5_q.pdf'
set multiplot layout 2,3 margins .07,.99,.08,.95 spacing .06,.1
unset arrow
set xrange [-12:12]; set xtics 4; set format x '%g'; set xlabel 'Q = M(⁴He p π−) − m(⁴He) − m(Λ)  [MeV]'; set yrange [*:*]; set ylabel 'SE − expected  (pairs / 0.5 MeV)'
set key top right font ",7"
set arrow 1 from -3.12, graph 0 to -3.12, graph 1 nohead dt 2 lw 1.2 lc rgb P front
do for [c in "tight moderate imp5 moderate_tight imp5_moderate imp5_tight"] {
  t = c; t = (c eq 'imp5_tight' ? 'Imp5 \ tight' : (c eq 'imp5_moderate' ? 'Imp5 \ moderate' : (c eq 'moderate_tight' ? 'moderate \ tight' : (c eq 'imp5' ? 'Imp5' : c))))
  set title t offset 0,-.5
  col = (c eq 'tight' ? T : (c[1:8] eq 'moderate' ? R : M))
  plot 0 w l dt 2 lc rgb '#788899' notitle, 'data/qlowT_'.c.'.tsv' u 1:2:3 w e pt 7 ps .4 lc rgb col t 'data', \
       'data/qlowT_'.c.'_fit.tsv' u 1:2 w l lw 1.2 lc rgb I t 'fit (total)', '' u 1:3 w l lw 1 dt 4 lc rgb P t '⁵ΛHe term (Q = −3.12)'
}
unset multiplot
