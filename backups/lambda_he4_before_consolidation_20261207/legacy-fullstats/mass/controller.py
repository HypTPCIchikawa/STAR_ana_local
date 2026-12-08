"""Reconstruct the two loose profiles in bounded period batches."""
import concurrent.futures
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import shutil
import subprocess as sp
import sys
import threading
import traceback
import time

D=Path(__file__).resolve().parent
W=D.parent
R,M,REFERENCE=map(Path,sys.argv[1:])
SPEC=json.loads((D/'manifest.json').read_text())
CUTS=('moderate','imp5')
LOCK=threading.Lock()
RESERVE=400_000_000_000
ONGOING={}
STOP=threading.Event()
BLOCKED={}
BLOCKED_REPLAY={}


class IncompleteInputs(RuntimeError):
    def __init__(self, key, shards):
        self.shards = shards
        super().__init__(f'{key}: {len(shards)} incomplete original input shards')


class UnavailableReplay(RuntimeError):
    pass


def status(p,phase,**extra):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(dict(phase=phase,utc=datetime.now(timezone.utc).isoformat(),**extra),indent=2)+'\n')
    tmp.replace(p)


def command(args, *, cwd=None, retry=False):
    for attempt in range(3 if retry else 1):
        try:
            return sp.run(args,cwd=cwd,capture_output=True,text=True,check=True,timeout=75).stdout
        except (sp.TimeoutExpired,sp.CalledProcessError):
            if not retry or attempt==2:
                raise
            time.sleep(8*(attempt+1))


def quota():
    info=command(['/usr/lpp/mmfs/bin/mmlsquota','-u','yichikawa','-Y','rcf.bnl.gov:gpfs:star-pwg'],retry=True).splitlines()
    header=next(l for l in info if l.startswith('mmlsquota:user:HEADER:')).split(':')
    row=next(l for l in info if l.startswith('mmlsquota:user:0:')).split(':')
    f=dict(zip(header,row))
    assert f['blockGrace']=='none',f['blockGrace']
    return 1024*(int(f['blockQuota'])-int(f['blockUsage'])-int(f['blockInDoubt']))


def queue(cluster):
    try:
        raw=command(['condor_q',str(cluster),'-af','ProcId','JobStatus'],retry=True)
        return [(int(i),int(j)) for i,j in (line.split() for line in raw.splitlines())]
    except (sp.TimeoutExpired,sp.CalledProcessError):
        raw=command(['condor_q','-af','ClusterId','ProcId','JobStatus'],retry=True)
        return [(int(i),int(j)) for c,i,j in (line.split() for line in raw.splitlines())
                if int(c)==int(cluster)]


def monitor(cluster):
    while True:
        try:
            active=queue(cluster)
            if not active:
                return
            stalled=[f'{cluster}.{p}' for p,s in active if s==5]
            if stalled:
                # Only remove the held attempts. Their source inputs remain available for retry.
                print('HELD',cluster,command(['condor_q',str(cluster),'-af','ProcId','HoldReason']),flush=True)
                command(['condor_rm',*stalled])
        except (sp.TimeoutExpired,sp.CalledProcessError,ValueError) as error:
            print('CONDOR_MONITOR_RETRY',cluster,repr(error),
                  (getattr(error,'stderr',None) or '')[-1200:],flush=True)
        time.sleep(45)


def submit(directory, name, worker, args, variables, inputs, disk):
    queue_file=directory/(name+'.queue')
    submit_file=directory/(name+'.sub')
    log=directory/(name+'.cluster')
    if log.is_file():
        m=re.fullmatch(r'(\d+)\.0 - (\d+)\.(\d+)\s*',log.read_text())
        assert m and m[1]==m[2] and int(m[3])+1==len(inputs),log
        return int(m[1])
    if submit_file.exists():
        raise RuntimeError(f'An earlier submission lacks a receipt: {submit_file}')
    with queue_file.open('x') as f:
        for row in inputs:
            f.write(' '.join(map(str,row))+'\n')
    text=f"""universe = vanilla
initialdir = {directory}
executable = {worker}
arguments = {args}
getenv = false
should_transfer_files = NO
request_cpus = 1
request_memory = 4096MB
request_disk = {disk}GB
log = {name}.events
output = logs/$(task).{name}.out
error = logs/$(task).{name}.err
queue {variables} from {queue_file}
"""
    submit_file.write_text(text)
    result=command(['condor_submit','-terse',submit_file.name],cwd=directory)
    log.write_text(result)
    m=re.fullmatch(r'(\d+)\.0 - (\d+)\.(\d+)\s*',result)
    assert m and m[1]==m[2] and int(m[3])+1==len(inputs),result
    return int(m[1])


def run_replay(directory, key, tree_list, conf, total, receipt):
    out=directory/'outputs'/f'{key}.root'
    if out.is_file():
        return out
    for attempt in range(2):
        id=f'{key}_a{attempt}'
        label=f'replay{attempt}'
        path=directory/'outputs'/f'{id}.root'
        if not path.is_file():
            cluster=submit(directory,label,W/'replay/worker.sh',
                           f'{directory} $(task) {M} {conf} {tree_list} {total}',
                           'task',[(id,)],4)
            status(receipt,'replaying_period',cluster=cluster,events=total)
            monitor(cluster)
        if not path.is_file():
            partial=path.with_name(path.stem+'.partial.root')
            log=directory/'logs'/f'{id}.analysis.log'
            marker=rf'FemtoLambda tree replay job={id} requested={total} completed={total} available={total} status=0 '
            if partial.is_file() and log.is_file() and re.search(marker,log.read_text(errors='replace')):
                with partial.open('rb') as binary:
                    assert binary.read(4)==b'root',partial
                partial.rename(path)
        if path.is_file():
            path.rename(out)
            return out
    raise UnavailableReplay(f'No completed replay for {key}')


def verify(directory, source, conf):
    macro=directory/'MakeLowYMethod6Input.C'
    if not macro.is_file():
        shutil.copy2(W/'report/mass_macros/MakeLowYMethod6Input.C',macro)
    input_list=directory/'verified_replay.list'
    input_list.write_text(str(source)+'\n')
    output=directory/'mass_projection.root'
    log=directory/'projection.log'
    if output.is_file():
        assert log.is_file() and 'LOW_Y_METHOD6_INPUT_PASS' in log.read_text(),output
        return output
    pending=directory/'mass_projection.pending.root'
    if pending.is_file():
        import uuid
        pending.rename(directory/('unverified_projection_'+uuid.uuid4().hex+'.root'))
    call=f'{macro}+("{input_list}","{pending}")'
    with log.open('w') as f:
        sp.run(['bash','script/singularity_root_batch.sh',str(conf),'root4star','-l','-b','-q',call],
               cwd=M,stdout=f,stderr=sp.STDOUT,check=True,timeout=1200)
    assert pending.is_file() and 'LOW_Y_METHOD6_INPUT_PASS' in log.read_text(),log
    pending.rename(output)
    return output


def period(cut,i):
    gp=SPEC['periods'][str(i)]
    key=f'{cut}_{i:02}'
    done=D/'periods'/key
    state=done/'state.json'
    phase=json.loads(state.read_text())['phase'] if state.is_file() else None
    if phase=='complete_verified':
        return
    if phase=='blocked_replay' and not (done/'outputs'/f'{key}.root').is_file():
        raise UnavailableReplay(f'No completed replay for {key}')
    scratch=D/'temporary'/key
    for base in (done,scratch):
        (base/'outputs').mkdir(parents=True,exist_ok=True)
    (done/'logs').mkdir(exist_ok=True)
    if not (scratch/'logs').exists():
        (scratch/'logs').symlink_to(done/'logs',target_is_directory=True)
    write,replay=(SPEC['configs'][cut][s] for s in ('write','replay'))
    expected={f'{key}_{t["index"]:03}':t for t in gp['tasks']}
    def missing():
        return [id for id in expected if not (scratch/'outputs'/f'{id}.root').is_file()]
    if phase=='blocked_input_counts':
        pending=missing()
        if pending:
            raise IncompleteInputs(key,pending)
    reserved=int(gp['originalTreeBytes']*1.6)+3_000_000_000
    def charged(folder):
        extra=0
        for obj in folder.glob('*.root'):
            try:
                extra+=obj.stat().st_size
            except FileNotFoundError:
                continue
        return extra
    while not STOP.is_set():
        try:
            with LOCK:
                free=quota()
                outstanding=sum(max(0,budget-charged(D/'temporary'/old/'outputs'))
                                for old,budget in ONGOING.items())
                remaining=max(0,reserved-charged(scratch/'outputs'))
                if free >= RESERVE+outstanding+remaining:
                    ONGOING[key]=reserved
                    break
            print('WAITING_FOR_HEADROOM',key,free,outstanding,remaining,flush=True)
        except (sp.TimeoutExpired,sp.CalledProcessError) as error:
            print('WAITING_FOR_QUOTA_SERVICE',key,repr(error),flush=True)
            status(state,'waiting_for_quota_service',cut=cut,period=i,error=repr(error))
        STOP.wait(60)
    else:
        return
    try:
        cl=[]
        for attempt in range(3):
            pending=missing()
            if not pending:
                break
            label=f'producer{attempt}'
            args=f'{scratch} $(task) {M} {write} $(input) $(read) $(stored) -1 {label}'
            rows=[(id,expected[id]['inputList'],expected[id]['read'],expected[id]['stored']) for id in pending]
            # On session recovery, preserve the original per-attempt queue membership.
            previous=done/(label+'.queue')
            if previous.is_file():
                rows=[line.split() for line in previous.read_text().splitlines()]
            cluster=submit(done,label,D/'producer.sh',args,'task,input,read,stored',rows,18)
            cl.append(cluster)
            status(state,'producing',cluster=cluster,cut=cut,period=i,pending=len(pending),
                   quotaAtAdmission=free,transientBudget=reserved)
            monitor(cluster)
        pending=missing()
        if pending:
            raise IncompleteInputs(key,pending)
        roots=[scratch/'outputs'/f'{id}.root' for id in expected]
        tree_list=done/'tree_inputs.list'
        tree_list.write_text(''.join(str(p)+'\n' for p in roots))
        allocations={str(p):p.stat().st_size for p in roots}
        ready=run_replay(done,key,tree_list,replay,gp['storedEvents'],state)
        projected=verify(done,ready,replay)
        status(done/'verified.json','complete_verified',clusters=cl,cut=cut,period=i,
               root=str(ready),rootBytes=ready.stat().st_size,massProjection=str(projected),
               read=gp['inputEvents'],stored=gp['storedEvents'],orderedShards=allocations)
        # These trees are regenerated work products for this period. The originals,
        # inputs, receipts, per-worker logs and the committed replay are preserved.
        shutil.rmtree(scratch)
        status(state,'complete_verified',period=i,cut=cut,root=str(ready),rightSized=True)
        print('MASS_PERIOD_VERIFIED',cut,i,gp['storedEvents'],flush=True)
    finally:
        with LOCK:
            ONGOING.pop(key)


def check_pilots():
    retry=D/'pilot'/'retry_cluster.txt'
    if not retry.is_file():
        raise RuntimeError(f'missing XRootD producer pilot receipt {retry}')
    cluster=int(retry.read_text().split('.',1)[0])
    monitor(cluster)
    for cut in CUTS:
        p=D/'pilot/outputs'/f'pilot_{cut}.root'
        assert p.is_file(),p
        line=(D/'pilot/logs'/f'pilot_{cut}.a1.analysis.log').read_text(errors='replace')
        match=re.search(r'requested=(\d+) completed=\1 reconstructed=(\d+) status=0 RealTime=',line)
        assert match,cut
        sample=D/'pilot'/f'multi_{cut}.list'
        sample.write_text(str(p)+'\n')
        replay=SPEC['configs'][cut]['replay']
        stage=D/'pilot'/f'replay_{cut}'
        for sub in ('logs','outputs'):
            (stage/sub).mkdir(parents=True,exist_ok=True)
        out=run_replay(stage,f'pilot_{cut}',sample,replay,int(match[2]),stage/'state.json')
        verify(stage,out,replay)
    print('MASS_PILOT_CHAIN_COMPLETE',flush=True)


def lane(tasks):
    for cut,i in tasks:
        if STOP.is_set():
            break
        try:
            period(cut,i)
        except IncompleteInputs as error:
            key=f'{cut}_{i:02}'
            print('PERIOD_REQUIRES_ATTENTION',key,str(error),error.shards,flush=True)
            status(D/'periods'/key/'state.json','blocked_input_counts',
                   cut=cut,period=i,missing=error.shards,error=str(error))
            with LOCK:
                BLOCKED[key]=error.shards
                if not STOP.is_set():
                    status(D/'state.json','producing_periods',total=40,lanes=4,blocked=BLOCKED,
                           blockedReplay=BLOCKED_REPLAY)
        except UnavailableReplay as error:
            key=f'{cut}_{i:02}'
            print('REPLAY_REQUIRES_ATTENTION',key,str(error),flush=True)
            status(D/'periods'/key/'state.json','blocked_replay',
                   cut=cut,period=i,error=str(error))
            with LOCK:
                BLOCKED_REPLAY[key]=str(error)
                if not STOP.is_set():
                    status(D/'state.json','producing_periods',total=40,lanes=4,blocked=BLOCKED,
                           blockedReplay=BLOCKED_REPLAY)
        except BaseException as error:
            with LOCK:
                STOP.set()
                status(D/'state.json','attention_required',cut=cut,period=i,error=repr(error),
                       blocked=BLOCKED,blockedReplay=BLOCKED_REPLAY)
            print('PERIOD_REQUIRES_ATTENTION',cut,i,repr(error),flush=True)
            traceback.print_exc()
            raise


def main():
    status(D/'state.json','resuming_existing_production')
    check_pilots()
    status(D/'state.json','producing_periods',total=40,lanes=4)
    work=[(cut,i) for i in range(20) for cut in CUTS]
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            jobs=[pool.submit(lane,work[i::4]) for i in range(4)]
            for job in concurrent.futures.as_completed(jobs):
                job.result()
    except Exception as err:
        status(D/'state.json','attention_required',error=repr(err),blocked=BLOCKED,
               blockedReplay=BLOCKED_REPLAY)
        raise
    if BLOCKED or BLOCKED_REPLAY:
        status(D/'state.json','attention_required',periods=40-len(BLOCKED)-len(BLOCKED_REPLAY),
               total=40,blocked=BLOCKED,blockedReplay=BLOCKED_REPLAY)
        return
    assert all(json.loads((D/'periods'/f'{c}_{i:02}'/'state.json').read_text())['phase']=='complete_verified'
               for i in range(20) for c in CUTS)
    status(D/'state.json','all_loose_periods_verified',periods=40)
    print('MASS_ALL_PRODUCTION_COMPLETE',flush=True)

if __name__=='__main__':
    main()
