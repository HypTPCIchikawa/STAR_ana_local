set encoding utf8
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
set datafile commentschars '#'
set term pdfcairo noenhanced color font 'DejaVu Sans,8' size 7.08in,6.40in
set output 'fig8_lowk_tight.pdf'
set multiplot
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.6350; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  SE  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 1438,  zero-count bins: 9\nχ² fit: ndf 56, purity 95.61±0.33%\nlikelihood: ndf 65, purity 93.92±0.47%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_tight_c00_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_tight_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_tight_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.5500; set tmargin at screen 0.6350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-4.5:4.5]; set ytics 2; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_tight_c00_60_SE_0.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_tight_c00_60_SE_0.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.6350; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [8.4:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  ME  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 283708,  zero-count bins: 0\nχ² fit: ndf 65, purity 94.89±0.03%\nlikelihood: ndf 65, purity 94.85±0.03%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_tight_c00_60_ME_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?10.5:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_tight_c00_60_ME_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_tight_c00_60_ME_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.5500; set tmargin at screen 0.6350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-25:25]; set ytics 10; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_tight_c00_60_ME_0.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_tight_c00_60_ME_0.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.1350; set tmargin at screen 0.4650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  SE  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 4898,  zero-count bins: 5\nχ² fit: ndf 60, purity 95.10±0.16%\nlikelihood: ndf 65, purity 94.86±0.23%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_tight_c00_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_tight_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_tight_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.0500; set tmargin at screen 0.1350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-4.5:4.5]; set ytics 2; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_tight_c00_60_SE_1.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_tight_c00_60_SE_1.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.1350; set tmargin at screen 0.4650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [27.6:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  ME  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 941919,  zero-count bins: 0\nχ² fit: ndf 65, purity 95.19±0.01%\nlikelihood: ndf 65, purity 95.15±0.02%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_tight_c00_60_ME_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?34.5:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_tight_c00_60_ME_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_tight_c00_60_ME_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.0500; set tmargin at screen 0.1350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-25:25]; set ytics 10; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_tight_c00_60_ME_1.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_tight_c00_60_ME_1.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
unset multiplot
set term pdfcairo noenhanced color font 'DejaVu Sans,8' size 7.08in,6.40in
set output 'fig9_lowk_moderate.pdf'
set multiplot
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.6350; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  SE  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 2252,  zero-count bins: 1\nχ² fit: ndf 64, purity 88.87±0.35%\nlikelihood: ndf 65, purity 87.68±0.61%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_moderate_c00_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_moderate_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_moderate_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.5500; set tmargin at screen 0.6350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-4.5:4.5]; set ytics 2; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_moderate_c00_60_SE_0.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_moderate_c00_60_SE_0.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.6350; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [22.5:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  ME  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 429110,  zero-count bins: 0\nχ² fit: ndf 65, purity 89.70±0.02%\nlikelihood: ndf 65, purity 89.69±0.04%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_moderate_c00_60_ME_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?28.125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_moderate_c00_60_ME_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_moderate_c00_60_ME_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.5500; set tmargin at screen 0.6350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-25:25]; set ytics 10; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_moderate_c00_60_ME_0.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_moderate_c00_60_ME_0.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.1350; set tmargin at screen 0.4650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  SE  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 7375,  zero-count bins: 0\nχ² fit: ndf 65, purity 90.14±0.15%\nlikelihood: ndf 65, purity 89.81±0.30%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_moderate_c00_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_moderate_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_moderate_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.0500; set tmargin at screen 0.1350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-4.5:4.5]; set ytics 2; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_moderate_c00_60_SE_1.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_moderate_c00_60_SE_1.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.1350; set tmargin at screen 0.4650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [66.6:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  ME  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 1409270,  zero-count bins: 0\nχ² fit: ndf 65, purity 90.15±0.01%\nlikelihood: ndf 65, purity 90.13±0.02%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_moderate_c00_60_ME_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?83.25:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_moderate_c00_60_ME_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_moderate_c00_60_ME_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.0500; set tmargin at screen 0.1350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-25:25]; set ytics 10; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_moderate_c00_60_ME_1.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_moderate_c00_60_ME_1.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
unset multiplot
set term pdfcairo noenhanced color font 'DejaVu Sans,8' size 7.08in,6.40in
set output 'fig10_lowk_imp5.pdf'
set multiplot
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.6350; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [1.5:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  SE  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 8274,  zero-count bins: 0\nχ² fit: ndf 65, purity 57.07±0.41%\nlikelihood: ndf 65, purity 56.65±0.76%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_imp5_c00_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?1.875:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_imp5_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_imp5_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.5500; set tmargin at screen 0.6350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-4.5:4.5]; set ytics 2; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_imp5_c00_60_SE_0.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_imp5_c00_60_SE_0.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.6350; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [365.1:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  ME  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 1414230,  zero-count bins: 0\nχ² fit: ndf 65, purity 62.84±0.05%\nlikelihood: ndf 65, purity 62.80±0.05%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_imp5_c00_60_ME_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?456.375:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_imp5_c00_60_ME_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_imp5_c00_60_ME_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.5500; set tmargin at screen 0.6350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-25:25]; set ytics 10; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_imp5_c00_60_ME_0.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_imp5_c00_60_ME_0.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.1350; set tmargin at screen 0.4650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [6.3:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  SE  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 25481,  zero-count bins: 0\nχ² fit: ndf 65, purity 61.40±0.22%\nlikelihood: ndf 65, purity 61.26±0.40%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_imp5_c00_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?7.875:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_imp5_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_imp5_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.0500; set tmargin at screen 0.1350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-4.5:4.5]; set ytics 2; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_imp5_c00_60_SE_1.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_imp5_c00_60_SE_1.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.1350; set tmargin at screen 0.4650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [1173:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  ME  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 4606114,  zero-count bins: 0\nχ² fit: ndf 65, purity 63.66±0.02%\nlikelihood: ndf 65, purity 63.62±0.03%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_imp5_c00_60_ME_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?1466.25:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_imp5_c00_60_ME_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_imp5_c00_60_ME_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.0500; set tmargin at screen 0.1350
set format x '%.2f'; set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8; set yrange [-25:25]; set ytics 10; set ylabel 'pull' offset 1.8,0; unset key
plot 0 w l dt 2 lc rgb '#788899', 'data/lowk_fx_h1_imp5_c00_60_ME_1.pts.tsv' u ($1-.00015):5 w p pt 7 ps .22 lc rgb '#B03A2E', 'data/lowk_Cfx_h1_imp5_c00_60_ME_1.pts.tsv' u ($1+.00015):5 w p pt 7 ps .22 lc rgb '#2D5583'
set ytics autofreq
unset multiplot
set term pdfcairo noenhanced color font 'DejaVu Sans,8' size 7.08in,7.60in
set output 'fig11_lowk_current.pdf'
set multiplot
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.6867; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  SE  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 4898,  zero-count bins: 5\nχ² fit: ndf 59, purity 94.51±0.16%\nlikelihood: ndf 64, purity 93.69±0.30%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_h2_tight_c00_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_h2_tight_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Ch2_tight_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.6867; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  SE  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.20 GeV/c\nN(fit range) = 11498,  zero-count bins: 1\nχ² fit: ndf 63, purity 95.40±0.12%\nlikelihood: ndf 64, purity 94.79±0.15%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_h2_tight_c00_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_h2_tight_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Ch2_tight_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.3533; set tmargin at screen 0.6317
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  SE  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 7375,  zero-count bins: 0\nχ² fit: ndf 64, purity 89.42±0.15%\nlikelihood: ndf 64, purity 88.66±0.28%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_h2_moderate_c00_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_h2_moderate_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Ch2_moderate_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.3533; set tmargin at screen 0.6317
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  SE  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.20 GeV/c\nN(fit range) = 16880,  zero-count bins: 0\nχ² fit: ndf 64, purity 90.27±0.10%\nlikelihood: ndf 64, purity 89.89±0.19%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_h2_moderate_c00_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_h2_moderate_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Ch2_moderate_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.0500; set tmargin at screen 0.2983
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x '%.2f'
set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8
set logscale y; set yrange [6.3:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  SE  0–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 25481,  zero-count bins: 0\nχ² fit: ndf 64, purity 60.33±0.41%\nlikelihood: ndf 64, purity 60.13±0.41%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_h2_imp5_c00_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?7.875:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_h2_imp5_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Ch2_imp5_c00_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.0500; set tmargin at screen 0.2983
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x '%.2f'
set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8
set logscale y; set yrange [16.8:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  SE  0–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.20 GeV/c\nN(fit range) = 55940,  zero-count bins: 0\nχ² fit: ndf 64, purity 62.65±0.15%\nlikelihood: ndf 64, purity 62.55±0.26%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_h2_imp5_c00_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?21:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_h2_imp5_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Ch2_imp5_c00_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
unset multiplot
set term pdfcairo noenhanced color font 'DejaVu Sans,8' size 7.08in,7.60in
set output 'fig12_lowk_c20_60.pdf'
set multiplot
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.6867; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  SE  20–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 86,  zero-count bins: 42\nχ² fit: ndf 23, purity 74.64±6.38%\nlikelihood: ndf 65, purity 91.03±2.49%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_tight_c20_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_tight_c20_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_tight_c20_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.6867; set tmargin at screen 0.9650
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'tight  SE  20–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 280,  zero-count bins: 30\nχ² fit: ndf 35, purity 92.42±1.73%\nlikelihood: ndf 65, purity 92.91±1.20%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_tight_c20_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_tight_c20_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_tight_c20_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.3533; set tmargin at screen 0.6317
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  SE  20–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 149,  zero-count bins: 26\nχ² fit: ndf 39, purity 77.41±3.43%\nlikelihood: ndf 65, purity 82.85±3.05%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_moderate_c20_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_moderate_c20_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_moderate_c20_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.3533; set tmargin at screen 0.6317
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x ''
unset xlabel
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'moderate  SE  20–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 479,  zero-count bins: 11\nχ² fit: ndf 54, purity 87.19±1.12%\nlikelihood: ndf 65, purity 85.26±1.47%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_moderate_c20_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_moderate_c20_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_moderate_c20_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.0750; set rmargin at screen 0.4880; set bmargin at screen 0.0500; set tmargin at screen 0.2983
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x '%.2f'
set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  SE  20–60%   k* 0–0.05 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.10 GeV/c\nN(fit range) = 509,  zero-count bins: 0\nχ² fit: ndf 65, purity 68.22±2.00%\nlikelihood: ndf 65, purity 49.00±3.40%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_imp5_c20_60_SE_0.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_imp5_c20_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_imp5_c20_60_SE_0.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
set lmargin at screen 0.5750; set rmargin at screen 0.9880; set bmargin at screen 0.0500; set tmargin at screen 0.2983
set xrange [1.0795:1.1505]; set xtics 1.08,.01,1.15; set format x '%.2f'
set xlabel 'm(pπ−) [GeV/c²]' offset 0,.8
set logscale y; set yrange [0.25:*]; set format y '%g'; set ylabel 'pairs / 1 MeV/c²' offset 1.8,0
set title 'imp5  SE  20–60%   k* 0.05–0.10 GeV/c' offset 0,-.75 font ',8'
set label 1 "fit window k* 0.00–0.15 GeV/c\nN(fit range) = 1532,  zero-count bins: 0\nχ² fit: ndf 65, purity 59.51±0.99%\nlikelihood: ndf 65, purity 57.61±1.73%" at graph .02,.95 left front font ',7' tc rgb '#263A4E'
set key at graph .99,.97 right top font ',7' samplen 2 spacing .85
plot 'data/lowk_fx_h1_imp5_c20_60_SE_1.pts.tsv' u 1:($2>0?$2:1/0):3 w e pt 7 ps .25 lw .6 lc rgb '#263A4E' t 'data', '' u 1:($6>0?0.3125:1/0) w p pt 9 ps .6 lc rgb '#E08A1E' t 'zero-count bin', 'data/lowk_fx_h1_imp5_c20_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#B03A2E' t 'χ² fit (current)', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#B03A2E' notitle, 'data/lowk_Cfx_h1_imp5_c20_60_SE_1.fit.tsv' u 1:2 w l lw 1.2 lc rgb '#2D5583' t 'Poisson likelihood', '' u 1:($3>0?$3:1/0) w l lw .9 dt 2 lc rgb '#2D5583' notitle
unset label 1; unset title; unset logscale y
unset multiplot
