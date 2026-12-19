set terminal pdfcairo enhanced color size 11in,8in font "Helvetica,14"
set output 'ythr_cf_two.pdf'
set multiplot layout 2,2 margins 0.08,0.98,0.08,0.95 spacing 0.08,0.12
set xlabel 'k* (GeV/c)'; set ylabel 'C(k*)'
set grid lc rgb '#dddddd'; set key top right box opaque font ",13"
f(c,s)=sprintf('cf_%s_c00_60_%s.tsv',c,s)
set style fill transparent solid 0.25 noborder
do for [c in "tight moderate"] {
  do for [r=1:2] {
    if (r==1) { set xrange [0:1]; set yrange [0.85:1.12]; set title sprintf('%s, 0-60%%, k* 0-1 GeV/c', c) }
    else      { set xrange [0:0.4]; set yrange [0.7:1.3]; set title sprintf('%s, 0-60%%, low k* (0-0.4 GeV/c)', c) }
    plot 1 lc rgb 'black' dt 2 lw 1.5 notitle, \
      f(c,'lt-0.500') u ($1-0.002):2:3 w yerrorbars pt 7 ps 0.7 lw 1.5 lc rgb '#1f4fbf' title 'y_{Lab} < -0.5', \
      f(c,'lt-0.375') u ($1+0.002):2:3 w yerrorbars pt 5 ps 0.7 lw 1.5 lc rgb '#d0441c' title 'y_{Lab} < -0.375'
  }
}
unset multiplot
