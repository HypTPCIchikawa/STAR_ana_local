set encoding utf8
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
LO='#2D5583'; HI='#C4661F'
d(y,c,g,m)=sprintf('data/cfy_%s_%s_%s_%s.tsv',y,c,g,m)
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,3.1in
# ---- Fig 1: 0-60%, k* 0-1.0, low-y vs high-y, Method 5 (filled) and 6 (open)
set output 'figy1_cf_full.pdf'
set multiplot layout 1,2 margins .07,.99,.15,.9 spacing .07,.1
set xrange [0:1.0]; set xtics 0.2; set format x '%.1f'; set xlabel 'k* [GeV/c]'; set yrange [0.6:1.3]; set ylabel 'C(k*)  (0–60%)'
set key top right font ",7" maxrows 2 width -2 samplen 1
set object 1 rect from 0.4, graph 0 to 0.5, graph 1 fc rgb '#EEF1F4' fs solid noborder behind
do for [c in "tight moderate"] {
  set title c offset 0,-.5
  plot 1 w l dt 2 lc rgb '#788899' notitle, \
    d('lowy',c,'c00_60','method5') u ($3-.003):4:5 w e pt 7 ps .38 lc rgb LO t 'y<−0.5  M5', d('lowy',c,'c00_60','method6') u ($3-.003):4 w p pt 6 ps .38 lc rgb LO t 'y<−0.5  M6', \
    d('highy',c,'c00_60','method5') u ($3+.003):4:5 w e pt 5 ps .35 lc rgb HI t 'y>−0.5  M5', d('highy',c,'c00_60','method6') u ($3+.003):4 w p pt 4 ps .35 lc rgb HI t 'y>−0.5  M6'
}
unset multiplot
# ---- Fig 2: zoom 0-0.3
set output 'figy2_cf_low.pdf'
set multiplot layout 1,2 margins .07,.99,.15,.9 spacing .07,.1
set xrange [0:0.3]; set xtics 0.05; set format x '%.2f'; set yrange [0.4:1.6]
unset object 1
do for [c in "tight moderate"] {
  set title c offset 0,-.5
  plot 1 w l dt 2 lc rgb '#788899' notitle, \
    d('lowy',c,'c00_60','method5') u ($3-.002):4:5 w e pt 7 ps .42 lc rgb LO t 'y<−0.5  M5', d('lowy',c,'c00_60','method6') u ($3-.002):4 w p pt 6 ps .42 lc rgb LO t 'y<−0.5  M6', \
    d('highy',c,'c00_60','method5') u ($3+.002):4:5 w e pt 5 ps .4 lc rgb HI t 'y>−0.5  M5', d('highy',c,'c00_60','method6') u ($3+.002):4 w p pt 4 ps .4 lc rgb HI t 'y>−0.5  M6'
}
unset multiplot
# ---- Fig 3: Method 5 - Method 6
set output 'figy3_m5_minus_m6.pdf'
set multiplot layout 1,2 margins .08,.99,.15,.9 spacing .08,.1
set xrange [0:1.0]; set xtics 0.2; set format x '%.1f'; set yrange [-0.08:0.04]; set ylabel 'C(Method 5) − C(Method 6)  (0–60%)'
set key bottom right font ",8" maxrows 2
do for [c in "tight moderate"] {
  set title c offset 0,-.5
  plot 0 w l dt 2 lc rgb '#788899' notitle, \
    '< paste '.d('lowy',c,'c00_60','method5').' '.d('lowy',c,'c00_60','method6') u 3:($4-$9) w lp pt 7 ps .35 lw 1 lc rgb LO t 'y<−0.5', \
    '< paste '.d('highy',c,'c00_60','method5').' '.d('highy',c,'c00_60','method6') u 3:($4-$9) w lp pt 5 ps .32 lw 1 lc rgb HI t 'y>−0.5'
}
unset multiplot
# ---- Fig 4: centrality 0-20% and 20-60%
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,5.6in
set output 'figy4_cf_centrality.pdf'
set multiplot layout 2,2 margins .07,.99,.08,.95 spacing .07,.1
set xrange [0:1.0]; set xtics 0.2; set format x '%.1f'; set yrange [0.5:1.4]; set ylabel 'C(k*)'
set key top right font ",7" maxrows 2 width -2 samplen 1
set object 1 rect from 0.4, graph 0 to 0.5, graph 1 fc rgb '#EEF1F4' fs solid noborder behind
CS="tight tight moderate moderate"; GS="c00_20 c20_60 c00_20 c20_60"; LS="0–20% 20–60% 0–20% 20–60%"
do for [k=1:4] {
  c=word(CS,k); g=word(GS,k)
  set title (c.'  '.word(LS,k)) offset 0,-.5
  plot 1 w l dt 2 lc rgb '#788899' notitle, \
    d('lowy',c,g,'method5') u ($3-.003):4:5 w e pt 7 ps .33 lc rgb LO t 'y<−0.5  M5', d('lowy',c,g,'method6') u ($3-.003):4 w p pt 6 ps .33 lc rgb LO t 'y<−0.5  M6', \
    d('highy',c,g,'method5') u ($3+.003):4:5 w e pt 5 ps .3 lc rgb HI t 'y>−0.5  M5', d('highy',c,g,'method6') u ($3+.003):4 w p pt 4 ps .3 lc rgb HI t 'y>−0.5  M6'
}
unset multiplot
