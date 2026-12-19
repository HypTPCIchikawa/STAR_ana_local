set terminal pdfcairo enhanced color size 11in,8in font "Helvetica,11"
set output 'ythr_cf.pdf'
set multiplot layout 2,2
set xrange [0:1]; set yrange [0.8:1.25]
set xlabel 'k* (GeV/c)'; set ylabel 'C(k*)  signal window, norm 0.4-0.5'
set grid; set key top right font ",9"
f(c,s)=sprintf('cf_%s_c00_60_%s.tsv',c,s)
cum="lt-0.500 lt-0.375 lt-0.250 lt-0.125 all"
cuml="y<-0.5 y<-0.375 y<-0.25 y<-0.125 all(y<0)"
sl="sl_lt-0.750 sl-0.750_-0.625 sl-0.625_-0.500 sl-0.500_-0.375 sl-0.375_-0.250 sl-0.250_-0.125"
sll="y<-0.75 [-0.75,-0.625) [-0.625,-0.5) [-0.5,-0.375) [-0.375,-0.25) [-0.25,-0.125)"
do for [c in "tight moderate"] {
  set title sprintf('%s 0-60%%: cumulative He4 y_{Lab} threshold', c)
  plot 1 lc rgb 'black' dt 2 notitle, for [i=1:5] f(c,word(cum,i)) u ($1+0.002*(i-3)):2:3 w yerrorlines pt 7 ps 0.4 lc i title word(cuml,i)
  set title sprintf('%s 0-60%%: He4 y_{Lab} slices', c)
  plot 1 lc rgb 'black' dt 2 notitle, for [i=1:6] f(c,word(sl,i)) u ($1+0.002*(i-3)):2:3 w yerrorlines pt 7 ps 0.4 lc i title word(sll,i)
}
unset multiplot
