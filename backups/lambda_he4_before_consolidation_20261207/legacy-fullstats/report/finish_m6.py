import csv
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys

D=Path(__file__).resolve().parent
W=D.parent
R,M,OLD=map(Path,sys.argv[1:4])
MODE=sys.argv[4] if len(sys.argv)>4 else 'full'
MAC=D/'mass_macros'
PLOT=D/'full'
FIT=D/'method6_full'
CUTS=('tight','moderate','imp5')
CENTS=('c00_60','c00_10','c10_20','c20_60')
sys.path.insert(0,str(R/'tools/kfparticle_summary'))
from method6_statistics import _method6_inputs, _normalization
from mass_half_statistics import ErrorModel, integral


def load(p):
    return json.loads(p.read_text())

def save(p,x):
    tmp=p.with_name(p.name+'.part')
    tmp.write_text(json.dumps(x,allow_nan=False,indent=2)+'\n')
    tmp.replace(p)

def root_call(cut,macro,args,out,stage,marker):
    cfg=f'config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_{cut}_replay.yaml'
    arg=str(MAC/(macro+'.C'))+'+('+','.join(json.dumps(a) for a in args)+')'
    with (out/stage).open('w') as log:
        subprocess.run(['bash','script/singularity_root_batch.sh',cfg,'root4star',
                        '-l','-b','-q',arg],cwd=M,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=3600)
    assert marker in (out/stage).read_text(errors='replace'),(out,stage)

def roots(cut):
    early=list(map(Path,(OLD/'matched_early81'/cut/'all.list').read_text().splitlines()))
    assert len(early)==3
    if cut=='tight':
        old=[W/'replay/outputs'/f'mass_{cut}_old_{i:02}.root' for i in range(20)]
    else:
        receipts=[load(W/'mass/periods'/f'{cut}_{i:02}'/'verified.json') for i in range(20)]
        assert all(x['phase']=='complete_verified' and x['cut']==cut and x['period']==i
                   for i,x in enumerate(receipts))
        old=[Path(x['root']) for x in receipts]
    paths=old+early
    assert len(paths)==len(set(paths))==23 and all(x.is_file() for x in paths)
    return paths

def extract(cut,paths,tag):
    out=FIT/cut/tag
    out.mkdir(parents=True,exist_ok=True)
    mass=out/'low_y_mass.root'
    listing=out/'inputs.list'
    expected=''.join(str(x)+'\n' for x in paths)
    if listing.exists():
        assert listing.read_text()==expected,listing
    else:
        listing.write_text(expected)
    if not mass.is_file():
        root_call(cut,'MakeLowYMethod6Input',[str(listing),str(mass)],out,
                  'projection.log','LOW_Y_METHOD6_INPUT_PASS')
    assert 'LOW_Y_METHOD6_INPUT_PASS' in (out/'projection.log').read_text()
    fits=out/'purity_fit_review.json'
    if not fits.is_file():
        root_call(cut,'ExtractPurityFitReview',[str(mass),str(out),str(MAC/'extract_settings.txt'),1.0],
                  out,'fit.log','EXTRACT_PURITY_FIT_REVIEW_COMPLETE')
    assert 'EXTRACT_PURITY_FIT_REVIEW_COMPLETE' in (out/'fit.log').read_text()
    return fits

def estimate_group(fits,g,output_curves=False):
    model=ErrorModel()
    y,p,why=_method6_inputs(model,g,fits['settings'])
    edges=g['kstarEdges']
    def which(a,b):
        return [i for i,(lo,hi) in enumerate(zip(edges,edges[1:])) if a<=(lo+hi)*.5<b]
    norm,note=_normalization(model,y,which(.4,.5))
    def region(ids):
        if norm is None or any(y[s][i] is None for s in ('SE','ME') for i in ids):
            return None
        se,me=[integral(y[s],ids) for s in ('SE','ME')]
        return None if me.value<=0 else model.estimate(norm*se/me)
    points=[region([i]) for i in range(50)]
    result=dict(points=points,low=region(which(0,.3)),high=region(which(.5,1)),
                firstSE=sum(sum(row['counts']) for row in g['method5Base']['SE'][:4]))
    if output_curves:
        result.update(edges=edges,purityEdges=g['method5PurityEdges'],
                      MEpurity=[None if x is None else model.estimate(x) for x in p['ME']],
                      SEpurity=[None if not x['full']['valid'] or x['full']['windowNtot']<=0 else
                                1-x['full']['background']/x['full']['windowNtot'] for x in g['methods']['method5']['SE']],
                      normalization=note)
    return result

def estimates(path,with_purity=False):
    fit=load(path)
    assert set(x['id'] for x in fit['groups'])==set(CENTS)
    return {g['id']:estimate_group(fit,g,with_purity) for g in fit['groups']}

def verify_baseline():
    for cut in CUTS:
        p=OLD/'matched_early81'/cut/'all'
        out=estimates(p/'purity_fit_review.json')
        ref=load(p/'method6.json')
        for cent in CENTS:
            indices=[x['cf'] for x in ref[cent]['points']][:50]
            for test,expected in zip(out[cent]['points'],indices):
                if test is None or expected is None:
                    assert test is expected,(cut,cent)
                else:
                    assert all(math.isclose(test[k],expected[k],rel_tol=1e-12,abs_tol=1e-14) for k in test)
    print('METHOD6_LOWMASS_ESTIMATOR_CLOSURE',flush=True)

def results(cut,paths):
    full=estimates(extract(cut,paths,'all'),True)
    jack=[]
    for i in range(23):
        omitted=extract(cut,[f for j,f in enumerate(paths) if i!=j],f'omit_{i:02}')
        jack.append(estimates(omitted))
        print('METHOD6_PERIOD_JACKKNIFE',cut,i,flush=True)
    return full,jack

def paired(value,base,test,ref):
    v=None if value is None else value['value']
    e=None if value is None else value['error']
    diff=None if value is None or base is None else v-base['value']
    scale=None if value is None or base is None or base['error']<=0 else e/base['error']
    err=None
    if all(x is not None and y is not None for x,y in zip(test,ref)):
        d=[x['value']-y['value'] for x,y in zip(test,ref)]
        err=math.sqrt(22/23*sum((x-statistics.mean(d))**2 for x in d))
    return [v,e,scale,diff,err]

def write(path,rows):
    with path.open('w') as f:
        for row in rows:
            f.write('\t'.join('NaN' if x is None else str(x) for x in row)+'\n')

def plots(data,jack):
    stats={}
    contrast={}
    for c in CUTS:
        stats[c]={}
        contrast[c]=[]
        for i,g in enumerate(CENTS):
            a,b=data[c][g],data['tight'][g]
            x,y=[t[g] for t in jack[c]],[t[g] for t in jack['tight']]
            lo=paired(a['low'],b['low'],[q['low'] for q in x],[q['low'] for q in y])
            stats[c][g]={'low':lo,'high':a['high'],'firstSE':a['firstSE'],
                         'missing':[i*.02 for i,x in enumerate(a['points']) if x is None]}
            contrast[c].append((i,lo[3],lo[4],lo[2]))
            rows=[]
            for j in range(50):
                p=paired(a['points'][j],b['points'][j],[q['points'][j] for q in x],[q['points'][j] for q in y])
                if p[0]==0 and p[1]==0:
                    p=[None]*5
                rows.append((j*.02,(j+1)*.02,(j+.5)*.02,*p))
            write(PLOT/f'cf_{c}_{g}.tsv',rows)
            write(PLOT/f'pur_{c}_{g}.tsv',[(.025+.05*j,
                   None if me is None else 100*me['value'],None if me is None else 100*me['error'],
                   None if se is None else 100*se)
                   for j,(me,se) in enumerate(zip(a['MEpurity'],a['SEpurity']))])
    save(PLOT/'method6_metrics.json',stats)
    for c in CUTS[1:]:
        write(PLOT/f'delta_{c}.dat',contrast[c])

def spectra(sources):
    out=FIT
    manifest=out/'mass_spectra.list'
    rows=[[cut,MAC/'extract_settings.txt',FIT/cut/'all/low_y_mass.root',*sources[cut]] for cut in CUTS]
    manifest.write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
    data=out/'integrated_mass.json'
    root_call('tight','ExtractReportMass',[str(manifest),str(data)],out,'mass_spectra.log','REPORT_MASS_PASS')
    mass=load(data)
    num={}
    for cut,items in mass.items():
        num[cut]={}
        for row in items:
            if row['cent']!='c00_60':
                continue
            kind=row['kind']
            kmax=row['kMax']
            if (kind,kmax) not in (('inclusive',0),('SE',.3),('ME',.3)):
                continue
            f=row['fitRow']['full']
            fit=row['fitRow']['fit']
            if f['valid']:
                num[cut][kind]={'N':f['windowNtot'],'purity':1-f['background']/f['windowNtot']}
            coefficients=fit['parameters'][3:6] if fit['numericallyValid'] else None
            p=[(x,y,None if coefficients is None else sum(c*x**i for i,c in enumerate(coefficients)))
               for x,y in zip(row['mass'],row['counts'])]
            write(PLOT/f'mass_{cut}_{kind}_{kmax:g}.tsv',p)
        assert (PLOT/f'mass_{cut}_inclusive_0.tsv').is_file(),cut
    save(PLOT/'invariant_mass_metrics.json',num)

def main():
    verify_baseline()
    if MODE=='test':
        return
    inputs={c:roots(c) for c in CUTS}
    # Compile the shared macros once, before the independent fit processes start.
    extract('tight',inputs['tight'],'all')
    with ThreadPoolExecutor(max_workers=3) as pool:
        result=list(pool.map(lambda c:results(c,inputs[c]),CUTS))
    data={c:x[0] for c,x in zip(CUTS,result)}
    jack={c:x[1] for c,x in zip(CUTS,result)}
    plots(data,jack)
    spectra(inputs)
    subprocess.run([sys.executable,str(D/'draw_m6_reference.py')],cwd=PLOT,check=True)
    for name in ('mass_inclusive_0','mass_SE_0.3','purity_060','cf_060_low','cf_centralities'):
        (PLOT/f'{name}.pdf').replace(PLOT/f'm6_{name}.pdf')
    for name in ('m6_estimates',):
        (PLOT/f'{name}.gp').write_text((D/'reference'/f'{name}.gp').read_text().replace(
            '[-.06:.14]','[*:*]').replace('[.51:1.08]','[*:*]'))
        subprocess.run(['gnuplot',f'{name}.gp'],cwd=PLOT,check=True)
    print('METHOD6_FULL_REPORT_PASS',flush=True)

if __name__=='__main__':
    main()
