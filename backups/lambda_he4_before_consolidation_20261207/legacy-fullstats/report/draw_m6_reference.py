from pathlib import Path
import subprocess

C = (
    ('tight','tight','#2D5583',7,-.002),
    ('moderate','moderate','#B75A1A',5,0.),
    ('imp5','Imp5','#126D60',9,.002),
)
LABELS = {'c00_60':'0–60%', 'c00_10':'0–10%', 'c10_20':'10–20%', 'c20_60':'20–60%'}

def script(name, body, width=7.08, height=2.6):
    proc = subprocess.run(['gnuplot'], text=True, input=f'''
set term pdfcairo noenhanced color font "DejaVu Sans,10" size {width}in,{height}in
set encoding utf8
set output '{name}.pdf'
set datafile missing 'NaN'
set border 3 lc rgb '#526477' lw 0.7
set grid ytics lc rgb '#E1E7ED'
set tics out nomirror scale 0.35 textcolor rgb '#263A4E'
set key horizontal samplen 1.35 spacing 1 font ",9" textcolor rgb '#263A4E'
set lmargin 8
set rmargin 2
set xtics autofreq
{body}
unset output
''', capture_output=True)
    if proc.returncode or proc.stderr:
        raise RuntimeError(name + ' ' + proc.stderr)
    assert Path(name+'.pdf').stat().st_size > 5000

def mass(kind, k, ylabel):
    specs = [f"'{f'mass_{c}_{kind}_{k}.tsv'}' u 1:2 w histeps lw 1.8 lc rgb '{col}' t '{name}'"
             for c,name,col,_,_ in C]
    specs += [f"'mass_{c}_{kind}_{k}.tsv' u 1:($2>0?$3:1/0) w lines lw 1.05 dt 2 lc rgb '{col}' notitle"
              for c,_,col,_,_ in C]
    script(f'mass_{kind}_{k}', f'''
set key top left
set xrange [1.08:1.15]
set xtics 0.01
set format x '%.2f'
set logscale y
set yrange [1:*]
set format y '10^%L'
set xlabel 'm(pπ−)   [GeV/c²]'
set ylabel '{ylabel} / 1 MeV/c²'
set object 1 rect from first 1.107,graph 0 to first 1.125,graph 1 back fc rgb '#E4ECF4' fs transparent solid .60 noborder
plot {', '.join(specs)}
''', height=2.57)

def purity(cent, legend, se):
    plots = []
    for c,name,col,mark,_ in C:
        filename=f'pur_{c}_{cent}.tsv'
        plots.append(f"'{filename}' u 1:2 w linespoints ps .45 pt {mark} lw 1.65 lc rgb '{col}' t '{name}'")
        if se:
            plots.append(f"'{filename}' u 1:4 w lines lw 1.15 dt 2 lc rgb '{col}' notitle")
    return f'''
{"set key bottom right" if legend else "unset key"}
set xrange [0:1]
set yrange [45:101.5]
set xtics .2
set ytics 10
set format x '%.1f'
set xlabel 'k*   [GeV/c]'
set ylabel 'Λ purity (%)'
set title '{LABELS[cent]}' offset 0,-0.45
plot {', '.join(plots)}
'''

def cf(cent, left, right, legend=True, paneltitle='', fmt='standard', show_norm=True):
    plots = []
    for c,name,col,mark,off in C:
        f = f"cf_{c}_{cent}.tsv"
        x = f'($3+{off})'
        if fmt=='standard':
            plots.append(f"'{f}' u {x}:4:5 w yerrorbars pt {mark} ps .53 lw 0.94 lc rgb '{col}' t '{name}'")
        elif c != 'tight':
            if fmt=='delta':
                plots.append(f"'{f}' u {x}:($3>=0.02?$7:1/0):8 w yerrorbars pt {mark} ps .53 lw 0.94 lc rgb '{col}' t '{name}'")
            else:
                plots.append(f"'{f}' u {x}:6 w points pt {mark} ps .53 lc rgb '{col}' t '{name}'")
    norm_info = ('''set object 2 rect from first .4,graph 0 to first .5,graph 1 back fc rgb '#E4ECF4' fs transparent solid .60 noborder'''
                 if show_norm and left==0 and right>.5 else 'unset object 2')
    missing = ('''set object 3 rect from first .54,graph 0 to first .60,graph 1 back fc rgb '#F5E5D9' fs transparent solid .72 noborder'''
                if False else 'unset object 3')
    baseline=0 if fmt=='delta' else 1
    tick = .05 if (right-left)<=.3 else .1 if left>.1 else .2
    yl = dict(standard='C(k*)',delta='C − C(tight)',ratio='σ / σ(tight)')[fmt]
    return f'''
{"set key top right" if legend else "unset key"}
{norm_info}
{missing}
set xrange [{left}:{right}]
set yrange [*:*]
set ytics autofreq
set xtics {tick}
set format x '{"%.2f" if tick<.1 else "%.1f"}'
set xlabel 'k*   [GeV/c]'
set ylabel '{yl}'
set title '{paneltitle}' offset 0,-0.40
plot {baseline} w l lw .85 dt 2 lc rgb '#788899' notitle, {', '.join(plots)}
'''

mass('inclusive','0','Λ candidates')
mass('SE','0.3','Same-event pairs')
mass('ME','0.3','Mixed-event pairs')
script('purity_060',purity('c00_60', True, True),height=2.57)
script('cf_060_low',cf('c00_60',0,.3),height=2.96)
script('cf_060_low_checks','set multiplot layout 1,2 margins .095,.982,.195,.91 spacing .114,.10\n' +
       cf('c00_60',0,.3,True,'Cut shift','delta')+
       cf('c00_60',0,.3,False,'Statistical error ratio','ratio')+
       '\nunset multiplot',height=2.28)
script('cf_060_full',cf('c00_60',0,1),height=2.95)
script('cf_060_high',cf('c00_60',.5,1),height=2.82)
body=['set multiplot layout 3,2 margins .084,.982,.075,.963 spacing .095,.092']
for cent in tuple(LABELS)[1:]:
    body += [cf(cent,0,.3,cent=='c00_10',LABELS[cent]+'   |   low k*'),
             cf(cent,0,1,False,LABELS[cent]+'   |   full range')]
body.append('unset multiplot')
script('cf_centralities','\n'.join(body),height=7.15)
body=['set multiplot layout 1,3 margins .092,.991,.205,.835 spacing .085,.0']
for cent in tuple(LABELS)[1:]:
    panel=purity(cent,False,False)
    if cent!='c00_10':
        panel=panel.replace("set ylabel 'Λ purity (%)'","unset ylabel")
    body.append(panel)
body.append('unset multiplot')
script('purity_centralities','\n'.join(body),height=2.10)
print('VECTOR_PLOTS_PASS')

