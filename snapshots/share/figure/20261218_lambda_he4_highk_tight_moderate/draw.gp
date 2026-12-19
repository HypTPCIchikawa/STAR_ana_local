set encoding utf8
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
T='#2D5583'; M='#B75A1A'; G='#8A96A3'; I='#126D60'
d(v,c,g,m)=sprintf('data/cf_%s_%s_%s_%s.tsv',v,c,g,m)
# ---- Fig 1: full k* range, 0-60%, tight and moderate, Method 5 vs Method 6
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,3.1in
set output 'fig1_cf_full.pdf'
set multiplot layout 1,2 margins .07,.99,.15,.9 spacing .07,.1
set xrange [0:1.0]; set xtics 0.2; set format x '%.1f'; set xlabel 'k* [GeV/c]'; set yrange [0.6:1.25]; set ylabel 'C(k*)  (0–60%, ⁴He y_lab < −0.5)'
set key bottom right font ",8"
set object 1 rect from 0.4, graph 0 to 0.5, graph 1 fc rgb '#EEF1F4' fs solid noborder behind
do for [c in "tight moderate"] {
  set title c offset 0,-.5
  plot 1 w l dt 2 lc rgb '#788899' notitle, d('Tfx_h1',c,'c00_60','method6') u ($3+.003):4:5 w e pt 5 ps .35 lc rgb G t 'Method 6 (ME purity on SE and ME)', \
       d('Tfx_h1',c,'c00_60','method5') u ($3-.003):4:5 w e pt 7 ps .4 lc rgb (c eq 'tight' ? T : M) t 'Method 5 (SE, ME purities separately)'
}
unset multiplot
# ---- Fig 2: zoom 0-0.3
set output 'fig2_cf_low.pdf'
set multiplot layout 1,2 margins .07,.99,.15,.9 spacing .07,.1
set xrange [0:0.3]; set xtics 0.05; set format x '%.2f'; set yrange [0.5:1.5]
unset object 1
do for [c in "tight moderate"] {
  set title c offset 0,-.5
  plot 1 w l dt 2 lc rgb '#788899' notitle, d('Tfx_h1',c,'c00_60','method6') u ($3+.002):4:5 w e pt 5 ps .4 lc rgb G t 'Method 6', \
       d('Tfx_h1',c,'c00_60','method5') u ($3-.002):4:5 w e pt 7 ps .45 lc rgb (c eq 'tight' ? T : M) t 'Method 5'
}
unset multiplot
# ---- Fig 3: Method 5 - Method 6
set output 'fig3_m5_minus_m6.pdf'
set multiplot layout 1,2 margins .08,.99,.15,.9 spacing .08,.1
set xrange [0:1.0]; set xtics 0.2; set format x '%.1f'; set yrange [-0.08:0.08]; set ylabel 'C_{M5} − C_{M6}' noenhanced
set ylabel 'C(Method 5) − C(Method 6)'
do for [c in "tight moderate"] {
  set title c offset 0,-.5
  plot 0 w l dt 2 lc rgb '#788899' notitle, '< paste '.d('Tfx_h1',c,'c00_60','method5').' '.d('Tfx_h1',c,'c00_60','method6') u 3:($4-$9) w lp pt 7 ps .4 lw 1 lc rgb (c eq 'tight' ? T : M) t 'improved fit (Tfx_h1)', \
       '< paste '.d('h2',c,'c00_60','method5').' '.d('h2',c,'c00_60','method6') u 3:($4-$9) w lp pt 6 ps .4 lw 1 dt 2 lc rgb G t 'production fit (h2)'
}
unset multiplot
# ---- Fig 4: centrality groups, Method 5, full range
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,5.6in
set output 'fig4_cf_centrality.pdf'
set multiplot layout 2,3 margins .07,.99,.08,.95 spacing .06,.1
set xrange [0:1.0]; set xtics 0.2; set format x '%.1f'; set yrange [0.4:1.5]; set ylabel 'C(k*)'
set object 1 rect from 0.4, graph 0 to 0.5, graph 1 fc rgb '#EEF1F4' fs solid noborder behind
CS="tight tight tight moderate moderate moderate"; GS="c00_10 c10_20 c20_60 c00_10 c10_20 c20_60"; LS="0–10% 10–20% 20–60% 0–10% 10–20% 20–60%"
do for [k=1:6] {
  c=word(CS,k); g=word(GS,k); col=(k<=3 ? T : M)
  set title (c.'  '.word(LS,k)) offset 0,-.5
  plot 1 w l dt 2 lc rgb '#788899' notitle, d('Tfx_h1',c,g,'method6') u ($3+.003):4:5 w e pt 5 ps .3 lc rgb G t 'Method 6', d('Tfx_h1',c,g,'method5') u ($3-.003):4:5 w e pt 7 ps .35 lc rgb col t 'Method 5'
}
unset multiplot
