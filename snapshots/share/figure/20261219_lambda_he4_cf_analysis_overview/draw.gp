set encoding utf8
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
BL='#2D5583'; OR='#C4661F'; GR='#147665'; GY='#788899'
set term pdfcairo enhanced color font "DejaVu Sans,9" size 7.08in,5.2in
# ---- Fig 2: Lambda mass, SE/ME, k*<1 and k*<0.1, tight, He4 y<-0.5, 0-60%
set output 'fig2_mass.pdf'
set multiplot layout 2,2 margins .09,.99,.09,.95 spacing .09,.12
set xrange [1.08:1.15]; set xtics 0.01; set format x '%.2f'; set xlabel 'M(p π⁻) [GeV/c²]'
set ylabel 'counts / 1 MeV/c²'; set key top right font ",7.5" samplen 1.5
set object 1 rect from 1.10708, graph 0 to 1.12484, graph 1 fc rgb '#E3ECF5' fs solid noborder behind
set object 2 rect from 1.08044, graph 0 to 1.10708, graph 1 fc rgb '#F4EEE6' fs solid noborder behind
set object 3 rect from 1.12484, graph 0 to 1.15, graph 1 fc rgb '#F4EEE6' fs solid noborder behind
F(s)=sprintf('data/mass_tight_%s.txt',s)
T(s)=s eq 'se_k100' ? 'SE（同一事象）  k* < 1.0 GeV/c' : s eq 'se_k010' ? 'SE  k* < 0.1 GeV/c' : s eq 'me_k100' ? 'ME（混合事象）  k* < 1.0 GeV/c' : 'ME  k* < 0.1 GeV/c'
do for [s in "se_k100 se_k010 me_k100 me_k010"] {
  set title T(s) offset 0,-.4; set logscale y; set format y '10^{%T}'; set yrange [(s eq 'se_k010' ? 0.5 : s eq 'se_k100' ? 50 : s eq 'me_k010' ? 100 : 1e4):*]
  plot F(s) u 2:(strcol(1) eq 'P' ? $3 : 1/0):4 w e pt 7 ps .3 lc rgb '#183044' t 'データ', \
       F(s) u 2:(strcol(1) eq 'C' ? $3 : 1/0) w l lw 1.6 lc rgb BL t 'fit（信号＋背景）', \
       F(s) u 2:(strcol(1) eq 'C' && $4>0 ? $4 : 1/0) w l lw 1.4 dt 2 lc rgb OR t '背景'
}
unset multiplot; unset object 1; unset object 2; unset object 3; unset logscale y; set format y '%g'
# ---- Fig 3: SE/ME k* spectra and raw ratio, tight and moderate
set output 'fig3_kstar.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,5.0in
set multiplot layout 2,2 margins .09,.99,.09,.95 spacing .09,.12
set xrange [0:1]; set xtics 0.2; set format x '%.1f'; set xlabel 'k* [GeV/c]'
set object 1 rect from 0.4, graph 0 to 0.5, graph 1 fc rgb '#EEF1F4' fs solid noborder behind
K(c)=sprintf('data/kstar_%s.tsv',c)
do for [c in "tight moderate"] {
  r=real(system(sprintf("head -1 %s | awk '{print $5}'",K(c))))
  set title sprintf('%s：k* 分布（信号窓）', c) offset 0,-.4; set ylabel 'ペア数 / 0.02 GeV/c'; set yrange [0:*]; set format y '%.0f'
  plot K(c) u 1:2:(sqrt($2)) w e pt 7 ps .35 lc rgb BL t 'SE', K(c) u 1:4 w l lw 1.4 lc rgb OR t sprintf('ME × %.4f（0.4–0.5で規格化）', r)
  set title sprintf('%s：SE / ME（規格化後）', c); set ylabel 'C(k*)'; set yrange [0.6:1.3]; set format y '%.1f'
  plot 1 w l dt 2 lc rgb GY notitle, K(c) u 1:($2/$4):(sqrt($2)/$4) w e pt 7 ps .35 lc rgb BL t 'SE / ME'
}
unset multiplot; unset object 1
# ---- Fig 4: purity vs k*
set output 'fig4_purity.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,2.8in
set multiplot layout 1,2 margins .09,.99,.16,.9 spacing .09,.1
set ylabel '純度 P(k*)'; set yrange [0.88:1.0]; set format y '%.2f'; set key bottom right
do for [c in "tight moderate"] {
  set title sprintf('%s：Λ純度（信号窓、0–60%%、⁴He y_Lab < −0.5）', c) offset 0,-.4
  plot sprintf('data/purity_%s.tsv',c) u ($3-.004):4:5 w e pt 7 ps .45 lc rgb BL t 'SE 純度', '' u ($3+.004):6:7 w e pt 5 ps .4 lc rgb OR t 'ME 純度'
}
unset multiplot
# ---- Fig 6: final CF, Method 5 vs 6, full and zoom
set output 'fig6_final_cf.pdf'
set term pdfcairo noenhanced color font "DejaVu Sans,9" size 7.08in,5.0in
set multiplot layout 2,2 margins .09,.99,.09,.95 spacing .09,.12
set ylabel 'C(k*)'; set key top right
C(c,m)=sprintf('data/cf_%s_%s.tsv',c,m)
do for [c in "tight moderate"] {
  set object 1 rect from 0.4, graph 0 to 0.5, graph 1 fc rgb '#EEF1F4' fs solid noborder behind
  set title sprintf('%s, 0–60%%, ⁴He y_Lab < −0.5', c); set xrange [0:1]; set xtics 0.2; set format x '%.1f'; set yrange [0.6:1.3]; set format y '%.1f'
  plot 1 w l dt 2 lc rgb GY notitle, C(c,'method5') u ($3-.003):4:5 w e pt 7 ps .38 lc rgb BL t 'Method 5', C(c,'method6') u ($3+.004):4:5 w e pt 6 ps .42 lw 1.2 lc rgb OR t 'Method 6'
  unset object 1
  set title sprintf('%s, 低 k* 拡大', c); set xrange [0:0.3]; set xtics 0.05; set format x '%.2f'; set yrange [0.4:1.6]
  plot 1 w l dt 2 lc rgb GY notitle, C(c,'method5') u ($3-.002):4:5 w e pt 7 ps .42 lc rgb BL t 'Method 5', C(c,'method6') u ($3+.002):4:5 w e pt 6 ps .5 lw 1.2 lc rgb OR t 'Method 6'
}
unset multiplot
