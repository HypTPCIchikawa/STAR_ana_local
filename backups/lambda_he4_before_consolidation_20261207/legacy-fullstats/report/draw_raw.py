import csv
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
D=ROOT/sys.argv[1]
REFERENCE=ROOT/'reference'
EPS=(1,8,16,32)
CENT={
    '0–60%': range(2,9), '0–10%':range(7,9),'10–20%':(6,),'20–30%':(5,),
    '30–40%':(4,),'40–50%':(3,),'50–60%':(2,),'20–60%':range(2,6),
}
WIN={'lowest':(0,.02),'low':(0,.3),'norm':(.4,.5),'high':(.5,1),
     'tail':(.6,1),'tailL':(.6,.8),'tailH':(.8,1),'regular':(0,1)}
YS=('all','Below','Above')

def load():
    h={}
    for p in csv.DictReader((D/'counts.tsv').open(),delimiter='\t'):
        key=tuple(p[k] for k in ('case','cohort','group','mode'))
        a=h.setdefault(key,{})
        i=tuple(int(p[k]) for k in ('ix','iy','iz'))
        assert i not in a,key
        a[i]=[float(p[k]) for k in ('n','var','xlo','xhi','ylo','yhi')]
    return h

H=load()

def hist(ep,cut,scope,source,mode):
    case=f'ep{ep}_merging{"On" if cut else "Off"}'
    return [H[case,p,source,mode] for p in scope]

def selection(ep,cut,cent,source='all',scope=('old','early'),ybins=None):
    out={}
    cents=[c+1 for c in CENT[cent]]
    for mode in ('SE','ME'):
        a=hist(ep,cut,scope,source,mode)
        coords=([(y,z) for y in ybins for z in cents] if ybins is not None else [(y,0) for y in cents])
        out[mode]=[tuple(sum(h[x,y,z][field] for h in a for y,z in coords)
                         for field in range(2)) for x in range(202)]
    return out

def bins(lo,hi):
    return set(range(1+round(lo/.005),1+round(hi/.005)))

def integrate(pairs,w):
    return tuple(sum(pairs[m][i][0] for i in w) for m in ('SE','ME'))

def measure(pairs,lo,hi):
    w=bins(lo,hi); norm=bins(*WIN['norm'])
    s,m=integrate(pairs,w); sn,mn=integrate(pairs,norm)
    assert min(sn,mn,m)>0,(s,m,sn,mn,lo,hi)
    cf=s*mn/(m*sn)
    ds=mn/(m*sn); dm=-cf/m
    variance=sum(
        (ds*(i in w)-cf/sn*(i in norm))**2*pairs['SE'][i][1] +
        (dm*(i in w)+cf/mn*(i in norm))**2*pairs['ME'][i][1]
        for i in w|norm)
    return dict(SE=int(s),ME=int(m),SEnorm=int(sn),MEnorm=int(mn),CF=cf,err=math.sqrt(variance))

def points(pairs):
    return [measure(pairs,i*.02,(i+1)*.02) for i in range(50)]

def results(pairs):
    return {key:measure(pairs,*bounds) for key,bounds in WIN.items()}

def record(name,values):
    (D/(name+'.dat')).write_text(''.join(' '.join(map(str,v))+'\n' for v in values))

def plot(name,text=None):
    if text is None:
        text=(REFERENCE/(name+'.gp')).read_text()
    gp=D/(name+'.gp')
    gp.write_text(text)
    run=subprocess.run(['gnuplot',gp.name],cwd=D,capture_output=True,text=True)
    assert run.returncode==0,run.stderr
    assert (D/(name+'.pdf')).stat().st_size>5000

def y_and_final(metrics):
    pairs=[selection(8,False,'0–60%',source=k) for k in YS]
    data=[points(x) for x in pairs]
    first=data[1][0]
    for j,q in enumerate(data):
        record('yhalf'+str(j),[(.01+.02*i,b['CF'],b['err']) for i,b in enumerate(q)])
        record('scaled'+str(j),[(.01+.02*i,b['SE']/b['SEnorm'],b['ME']/b['MEnorm']) for i,b in enumerate(q)])
    record('retention',[(.01+.02*i,*(100*data[1][i][mode]/b[mode] if b[mode] else float('nan')
                                        for mode in ('SE','ME'))) for i,b in enumerate(data[0])])
    record('final_060',[(.01+.02*i,b['CF'],b['err'],b['SE'],b['ME']) for i,b in enumerate(data[1])])
    with (REFERENCE/'ep8_final_CF_bins.tsv').open() as f:
        baseline=[row for row in csv.DictReader(f,delimiter='\t') if row['centrality']=='0-60%']
    assert len(baseline)==len(data[1])==50
    for b,row in zip(data[1],baseline):
        assert b['SE']==int(row['SE']) and b['ME']==int(row['ME'])
        assert abs(b['CF']-float(row['CF']))<1e-12
    assert first['SE']==11 and first['ME']==2029
    rr=[results(p) for p in pairs]
    for key in WIN:
        for mode in ('SE','ME'):
            assert rr[0][key][mode]==rr[1][key][mode]+rr[2][key][mode],(key,mode)
    metrics['Y']=rr
    for name in ('y_cf_low','y_cf_full','retention','final_low','final_full','scaled_pairs'):
        text=(REFERENCE/(name+'.gp')).read_text()
        if name in ('y_cf_low','y_cf_full','final_low','final_full'):
            text=re.sub(r'set yrange \[[^\n]+\]', 'set yrange [0:*]', text)
        plot(name,text)
    plot_v=[]
    for n in (4,8):
        step=8//n
        data=[]
        for b in range(n):
            ix=1+step*b
            p=selection(8,False,'0–60%','He4YLab',ybins=range(ix,ix+step))
            h=measure(p,*WIN['tail'])
            lo=-1+b/n; hi=lo+1/n
            data.append(((lo+hi)/2,lo,hi,h['CF'],h['err'],h['SEnorm'],h['SE']))
        record(f'ymesh{n}',data)
        plot_v.append(data)
    metrics['YLabMeshes']=plot_v
    plot('y_scan')
    plane=[measure(selection(8,False,'0–60%','EpdBin',ybins=(i+1,)),*WIN['tail'])
           for i in range(8)]
    record('plane',[(i,x['CF'],x['err']) for i,x in enumerate(plane)])
    metrics['ep8Plane']=plane
    plot('ep_planes',(REFERENCE/'ep_planes.gp').read_text().replace(
        'u 1:2 w lp pt 7','u 1:2:3 w yerrorbars pt 7'))

def angles(metrics):
    gs=[]
    for s in ('proton','pion'):
        hs=hist(8,False,('old','early'),s,'SE')
        data=[]
        inner=outer=0;vin=vout=cov=0
        for (i,j,k),t in sorted(hs[0].items(),key=lambda r:(r[0][1],r[0][0])):
            n,v=sum(x[i,j,k][0] for x in hs),sum(x[i,j,k][1] for x in hs)
            x0,x1,y0,y1=t[2:]
            if x0>=x1 or y0>=y1: continue
            data.append(((x0+x1)/2,(y0+y1)/2,x0,x1,y0,y1,n))
            area=(x1-x0)*(y1-y0)
            def frac(r):
                dx=max(0.,min(x1,r)-max(x0,-r))
                dy=max(0.,min(y1,r)-max(y0,-r))
                return dx*dy/area
            a=frac(.05)
            b=max(0.,frac(.10)-a)
            inner+=a*n; outer+=b*n
            vin+=a*a*v;vout+=b*b*v;cov+=a*b*v
        assert len(data)>0 and min(inner,outer)>0,s
        ratio=3*inner/outer
        err=ratio*math.sqrt(vin/inner**2+vout/outer**2-2*cov/(inner*outer))
        metrics['angles_'+s]={'ratio':ratio,'error':err,'inner':inner,'ring':outer}
        record('angular_'+s,data)
        gs.append(f"""
set title '{'Lambda proton – 4He' if s=='proton' else 'Lambda pion – 4He'}   |   inner/ring = {ratio:.3f} ± {err:.3f}'
set cbrange [0:*]
plot 'angular_{s}.dat' u 1:2:3:4:5:6:7 w boxxyerror lc palette notitle
""")
    plot('merging_fullstats',"""
set terminal pdfcairo enhanced size 7.1in,3in font 'DejaVu Sans,9'
set output 'merging_fullstats.pdf'
set encoding utf8
set multiplot layout 1,2 title 'All 23 periods  |  EP8  |  Raw SE, Lambda signal window'
set xrange [-.15:.15]
set yrange [-.15:.15]
set xlabel 'Δφ* [rad]'
set ylabel 'Δη'
set object 1 rect from -0.05,-0.05 to 0.05,0.05 front fillstyle empty border lc rgb '#D45535' lw 1.4
set style fill solid 1 noborder
set palette defined (0 '#fffef5',.5 '#75b9ab',1 '#305347')
set key off
"""+''.join(gs)+'\nunset multiplot\nunset output\n')

def eps(metrics):
    ref=selection(8,False,'0–60%')
    for cut in (False,True):
        for ep in EPS[1:]:
            a=selection(ep,cut,'0–60%')
            b=selection(1,cut,'0–60%')
            assert all(x[0]==y[0] for x,y in zip(a['SE'],b['SE'])),(ep,cut)
    maps={}
    for ep in EPS:
        o=selection(ep,False,'0–60%')
        y=selection(ep,True,'0–60%')
        maps[str(ep)]={ 'off':results(o), 'on':results(y),
                       'nOff': [int(sum(x[0] for x in o[k])) for k in ('SE','ME')],
                       'nOn': [int(sum(x[0] for x in y[k])) for k in ('SE','ME')] }
        record('ep'+str(ep),[(.01+.02*i,v['CF'],v['err'])
                            for i,v in enumerate(points(o))])
    metrics['ep']=maps
    record('ep_window',[(i,n,maps[str(n)]['off']['tail']['CF'],
        maps[str(n)]['off']['tailH']['CF']) for i,n in enumerate(EPS)])
    ordering=[x for x in CENT if x!='20–60%']
    record('high_cent',[(i,*[measure(selection(ep,False,x),*WIN['tail'])['CF'] for ep in EPS])
                         for i,x in enumerate(ordering)])
    off=points(ref); on=points(selection(8,True,'0–60%'))
    record('merging_diff',[(.01+.02*i,b['CF']-a['CF'],100*(b['CF']/a['CF']-1))
                           for i,(a,b) in enumerate(zip(off,on)) if a['CF']])
    for name in ('ep_windows','ep_tails','ep_cent','merging_change'):
        plot(name)
    metrics['cohort']={}
    for y,name in (('Below','low'),('Above','high')):
        rows=[]
        for i,ep in enumerate((1,8)):
            e=[measure(selection(ep,False,'0–60%',y,s),*WIN['high'])
               for s in (('old',),('early',),('old','early'))]
            metrics['cohort'][f'{name}_{ep}']=e
            rows.append((i,*[v for q in e for v in (q['CF'],q['err'])]))
        record('cohort_'+name,rows)
    old=(REFERENCE/'cohort_cf.gp').read_text()
    old=old.replace("t 'Previous 388 runs'", "t 'Previous cohort'").replace("t 'New 81 runs'","t 'Early cohort'")
    old=re.sub(r"(u \(\$1\+\.075\):4:5 [^\n]+)(\n)",r"\1, '' u ($1):6:7 w yerrorbars pt 9 ps .68 lc rgb '#147665' t 'Combined'\2",old)
    plot('cohort_cf',old)

def main():
    metrics={}
    y_and_final(metrics)
    angles(metrics)
    if D.name=='full':
        eps(metrics)
    (D/'raw_metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
    print('RAW_FIGURES_PASS',D.name,flush=True)

if __name__=='__main__':
    main()
