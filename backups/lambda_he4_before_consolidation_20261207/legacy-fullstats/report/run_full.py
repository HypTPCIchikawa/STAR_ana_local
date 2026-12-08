"""Recover the replay batch, then publish the refreshed report after all validations."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess as sp
import sys
import time

D=Path(__file__).resolve().parent
W=D.parent
R,M,REF,PUBLISHED=map(Path,sys.argv[1:])
sys.path.insert(0,str(W/'mass'))
# The shared scheduler helpers use the three path arguments at import.
arguments=sys.argv
sys.argv=sys.argv[:4]
import controller as batch
sys.argv=arguments
OUT=D/'full'
STATE=D/'state.json'
REPLAY=W/'replay'
ROOT_CONF='config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_he4YLab8_mix100.yaml'

def state(phase,**info):
    batch.status(STATE,phase,**info)

def log(args,name,where=R):
    with (D/name).open('w') as f:
        print(args,file=f,flush=True)
        sp.run(args,cwd=where,stdout=f,stderr=sp.STDOUT,check=True)

def wait_replay():
    specs=json.loads((REPLAY/'input_manifest.json').read_text())
    for row in specs:
        st=Path(row['root']).stat()
        assert (st.st_size,st.st_mtime_ns)==(row['bytes'],row['mtime_ns']),row['id']
        assert hashlib.sha256(Path(row['config']).read_bytes()).hexdigest()==row['configSha256'],row['id']
    cluster=int((REPLAY/'cluster.txt').read_text().split('.',1)[0])
    state('waiting_for_replay',cluster=cluster,periodConditions=len(specs))
    batch.monitor(cluster)
    # In the first batch older workers had no rg. Keep normal finished ROOTs and
    # recover fully closed partials with the original successful event marker.
    def recover(base,rows):
        for q in rows:
            key,n=q['id'],q['n']
            target=REPLAY/'outputs'/f'{key}.root'
            if target.is_file():
                continue
            done=base/'outputs'/f'{key}.root'
            partial=base/'outputs'/f'{key}.partial.root'
            source=done if done.is_file() else partial
            logfile=base/'logs'/f'{key}.analysis.log'
            if not (source.is_file() and logfile.is_file()):
                continue
            pattern=f'FemtoLambda tree replay job={key} requested={n} completed={n} available={n} status=0 '
            txt=logfile.read_text(errors='replace')
            if pattern not in txt or 'Segmentation violation' in txt:
                continue
            with source.open('rb') as f:
                assert f.read(4)==b'root',source
            source.replace(target)
    recover(REPLAY,specs)
    for attempt in range(2):
        pending=[q for q in specs if not (REPLAY/'outputs'/f'{q["id"]}.root').is_file()]
        if not pending:
            break
        retry=REPLAY/f'retry{attempt}'
        for name in ('logs','outputs'):
            (retry/name).mkdir(parents=True,exist_ok=True)
        args=f'{retry} $(task) $(project) $(conf) $(src) $(events)'
        fields='task,project,conf,src,events'
        items=[(row['id'],row['project'],row['config'],row['root'],row['n']) for row in pending]
        pinned=retry/'replay.queue'
        if pinned.is_file():
            items=[line.split() for line in pinned.read_text().splitlines()]
        cl=batch.submit(retry,'replay',REPLAY/'worker.sh',args,fields,items,4)
        state('retrying_replay',cluster=cl,count=len(items))
        batch.monitor(cl)
        recover(retry,pending)
    total=sum((REPLAY/'outputs'/f'{row["id"]}.root').is_file() for row in specs)
    assert total==38,total
    print('FULL_REPLAY_RECOVERED',total,flush=True)

def raw_figures():
    state('validating_combined_raw_figures')
    py=sys.executable
    log([py,str(D/'plan.py'),str(R),'full'],'plan.log')
    if not (OUT/'counts.tsv').is_file():
        exp=f'{D}/ExtractReportCounts.C+("{D}/full.plan","{OUT}/counts.tsv")'
        log(['bash','script/singularity_root_batch.sh',ROOT_CONF,'root4star','-l','-b','-q',exp],'raw_extract.log')
    assert 'FULL_REPORT_COUNTS_PASS 184' in (D/'raw_extract.log').read_text()
    log([py,str(D/'draw_raw.py'),'full'],'raw_draw.log')
    assert 'RAW_FIGURES_PASS full' in (D/'raw_draw.log').read_text()

def wait_mass():
    status=W/'mass/state.json'
    paths=[W/'mass/periods'/f'{c}_{i:02}'/'verified.json' for c in ('moderate','imp5') for i in range(20)]
    while True:
        case=json.loads(status.read_text()) if status.is_file() else {}
        if case.get('phase')=='attention_required':
            raise RuntimeError(case)
        n=sum(p.is_file() for p in paths)
        state('waiting_for_loose_cut_periods',complete=n,total=40)
        if n==40 and case.get('phase')=='all_loose_periods_verified':
            return
        if not batch.command(['tmux','-L','lambda_fullstats_20261201','list-sessions','-F','#{session_name}'],retry=True).split().count('mass'):
            raise RuntimeError('The mass controller is no longer running. See mass/controller.log.')
        time.sleep(45)

def document():
    state('fitting_full_sample_and_period_errors')
    log([sys.executable,str(D/'finish_m6.py'),str(R),str(M),str(REF)],'full_method6.log')
    assert 'METHOD6_FULL_REPORT_PASS' in (D/'full_method6.log').read_text()
    state('building_japanese_pdf')
    log([sys.executable,str(D/'compose_full.py')],'compose.log')
    target=OUT/'lambda_he4_cf_synthesis_fullstats_ja.pdf'
    tex=target.with_suffix('.tex')
    for turn in (1,2):
        log(['xelatex','-interaction=nonstopmode','-halt-on-error',tex.name],f'tex_{turn}.log',OUT)
    log(['gs','-q','-dBATCH','-dNOPAUSE','-sDEVICE=nullpage',str(target)],'pdf_validation.log')
    text=OUT/'pdf_text.txt'
    log(['gs','-q','-dBATCH','-dNOPAUSE','-sDEVICE=txtwrite','-sOutputFile='+str(text),str(target)],
        'pdf_text_validation.log')
    txt=text.read_text()
    for i in range(1,21):
        assert re.search(r'図\s*'+str(i)+r'(?!\d)',txt),(i,text)
    original=D/'reference/original.pdf'
    if PUBLISHED.read_bytes()==target.read_bytes():
        pass
    else:
        assert PUBLISHED.read_bytes()==original.read_bytes(),'original report changed during the run'
        draft=PUBLISHED.with_name(PUBLISHED.stem+'.fullstats.pending.pdf')
        shutil.copyfile(target,draft)
        assert draft.read_bytes()==target.read_bytes()
        draft.replace(PUBLISHED)
    state('complete_verified',pdf=str(PUBLISHED),figures=20,sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    print('PUBLISHED_FULL_STATISTICS_REPORT',PUBLISHED,flush=True)
    journal=sp.run([sys.executable,str(D/'record_complete.py'),str(W),str(R)],
                   capture_output=True,text=True)
    (D/'publication_record.log').write_text(journal.stdout+journal.stderr)
    if journal.returncode:
        state('complete_verified',pdf=str(PUBLISHED),figures=20,
              sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
              journal='review publication_record.log')


def main():
    try:
        wait_replay()
        raw_figures()
        wait_mass()
        document()
    except BaseException as e:
        previous=json.loads(STATE.read_text()) if STATE.is_file() else {}
        state('attention_required',error=repr(e),last=previous)
        raise

if __name__=='__main__':
    main()
