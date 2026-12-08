"""Verify an existing SUMS submission before resuming its collection."""
from collections import Counter
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import time

import yaml


def install_queue_retry(batch):
    query = batch.queue

    def queue(jobid):
        while True:
            try:
                return query(jobid)
            except subprocess.TimeoutExpired:
                # A stale scheduler RPC does not change the status of a submitted job.
                print(batch.stamp(), 'condor_q timed out for', jobid, 'retrying', flush=True)
                time.sleep(30)
    batch.queue = queue


def read(path):
    return json.loads(path.read_text())


def inspect(farm, name, label, input_list, max_files=19):
    loc = farm.W / label
    receipt = read(loc / 'native_inputs.json')
    jobid = receipt['jobid']
    assert re.fullmatch(r'[A-Fa-f0-9]{32}', jobid)
    conf = farm.R / 'config/mainconf' / ('main_' + name + '.yaml')
    frozen = read(loc / 'submit_attempt.json')['fingerprints']
    current = farm.checksums_for(conf)
    current[str(input_list)] = farm.batch.sha(input_list)
    assert current == frozen, 'Submission configuration or inputs changed'
    ident = name + '_' + label
    sign = ident + jobid
    log = (loc / 'submit.log').read_text(errors='replace')
    reports = re.findall(re.escape(ident)+r'([A-Fa-f0-9]{32})\.report',log)
    assert set(reports) == {jobid} and 'Scheduling successful' in log
    assert (farm.batch.RUN / (sign + '.report')).is_file()
    native = {int(i): files for i,files in receipt['workers'].items()}
    assert native and set(native) == set(range(len(native)))
    for i, files in native.items():
        actual = (farm.batch.RUN / (sign + '_' + str(i) + '.list')).read_text().splitlines()
        assert files == [s.split()[0] for s in actual if s.strip() and not s.lstrip().startswith('#')]
        assert 0 < len(files) <= max_files
    expected = [p.split()[0] for p in input_list.read_text().splitlines()]
    assert Counter(p for files in native.values() for p in files) == Counter(expected)
    assert len(set(expected)) == len(expected) == read(loc/'submit_attempt.json')['inputs']
    event = Path(receipt['eventLog'])
    assert event.is_file() and event.name == 'sched' + jobid + '.condor.log'
    runmeta = farm.batch.RUN / 'runmeta' / ('runmeta_' + ident + '_' + jobid + '.json')
    assert read(runmeta)['jobid'] == jobid
    return loc, conf, frozen, jobid, native, event, runmeta


def output_audit(farm, name, label, input_list, max_files):
    loc, conf, frozen, jobid, jobs, event, runmeta = inspect(farm, name, label, input_list, max_files)
    saved = loc/'output_audit.json'
    if saved.is_file():
        report = read(saved)
        assert report['jobid']==jobid
        assert {row['index']:row['inputs'] for row in report['results']+report['failures']} == jobs
        for row in report['results']:
            path = Path(row['root'])
            assert path.stat().st_size==row['bytes']
            with path.open('rb') as f:
                assert f.read(4)==b'root',path
        return report
    spec = importlib.util.spec_from_file_location('method6_native',farm.R/'script/watch_job_notify.py')
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    while True:
        started, terminal = native.parse_events(event.read_text(errors='replace'))
        q = farm.batch.queue(jobid)
        farm.state('waiting_'+label,jobid=jobid,workers=len(jobs),terminal=len(terminal),
                   queue=q,runmeta=str(runmeta),resumedWithoutSubmission=True)
        if len(started)==len(jobs) and set(terminal)==started and not q:
            break
        time.sleep(60)
    info = yaml.safe_load((farm.R/'config'/yaml.safe_load(conf.read_text())['analysis']).read_text())
    log_dir = Path(info['analysis']['logDir'])
    err_dir = Path(info['analysis']['errDir'])
    farm.state('auditing_completed_outputs',jobid=jobid,stage=label,workers=len(jobs))
    events = Counter(terminal.values())
    results, failures = [], []
    for i,files in sorted(jobs.items()):
        child = jobid+'_'+str(i)
        root = loc/'output'/f'{name}_{child}.root'
        stdout = log_dir/f'stdout.{child}.out'
        stderr = err_dir/f'stderr.{child}.err'
        log = tail(stdout, 98304) + '\n' + tail(stderr, 262144)
        raw = re.findall(r'^FemtoLambda job='+child+
                         r' requested=(\d+) completed=(\d+) reconstructed=(\d+) status=(\d+)',log,re.M)
        bad = [term for term in ('Encountered invalid entry or I/O error','Error in <TFile::ReadBuffer>',
                 'R__unzip','TBasket::ReadBasketBuffers','Segmentation violation','missing PicoDst tree')
               if term in log]
        bytes_root = root.stat().st_size if root.is_file() else 0
        header = False
        if bytes_root:
            with root.open('rb') as stream:
                header = stream.read(4)==b'root'
        footer = list(map(int,raw[0])) if len(raw)==1 else None
        if footer and footer[0]==footer[1] and footer[3]==0 and header and not bad:
            results.append(dict(index=i,inputs=files,root=str(root),bytes=bytes_root,
                                read=footer[1],stored=footer[2],jobid=jobid))
        else:
            failures.append(dict(index=i,inputs=files,rootHeader=header,footer=footer,signatures=bad))
    assert len(results)+len(failures)==len(jobs)
    assert all(farm.batch.sha(path)==h for path,h in frozen.items())
    report=dict(jobid=jobid,outcomes=dict(events),results=results,failures=failures)
    save(saved,report)
    return report


def tail(path, max_bytes):
    if not path.is_file():
        return ''
    with path.open('rb') as f:
        f.seek(0,2)
        f.seek(max(f.tell()-max_bytes,0))
        return f.read().decode(errors='replace')


def save(path, report):
    with path.open('x') as f:
        json.dump(report,f,indent=2)
        f.write('\n')


def producer_stage(farm, name, label, input_list, max_files, storage, rate):
    loc = farm.W/label
    if not loc.exists():
        try:
            success = farm.submit_stage(name,label,input_list,max_files,storage,rate,False)
            return dict(jobid=success['jobid'],results=success['results'],failures=[])
        except (AssertionError, FileNotFoundError):
            prior = read(farm.CURRENT)
            if (prior.get('phase')!='waiting_'+label or prior.get('queue') or
                    prior.get('terminal')!=prior.get('workers') or
                    not (loc/'native_inputs.json').is_file()):
                raise
    return output_audit(farm,name,label,input_list,max_files)


def recover_period(farm, name, label, input_list, max_files=19):
    result = producer_stage(farm,name,label,input_list,max_files,65536,4)
    retained = result['results']
    omitted = result['failures']
    stage_ids = [result['jobid']]
    for shard in (3,1):
        if not omitted:
            break
        retry = sorted(p for item in omitted for p in item['inputs'])
        assert len(retry)==len(set(retry)) and not set(retry) & {
            p for item in retained for p in item['inputs']}
        part = farm.W / f'{label}_retry{shard}.list'
        if part.is_file():
            assert part.read_text().splitlines()==retry
        else:
            with part.open('x') as f:
                f.write(''.join(p+'\n' for p in retry))
        r = producer_stage(farm,name,label+f'Retry{shard}',part,shard,8192,4)
        retained.extend(r['results'])
        omitted=r['failures']
        stage_ids.append(r['jobid'])
    if omitted:
        raise RuntimeError(f'{label} still has {sum(len(x["inputs"]) for x in omitted)} missing PicoDst inputs after retries')
    expected = [s.split()[0] for s in input_list.read_text().splitlines()]
    assert Counter(p for item in retained for p in item['inputs'])==Counter(expected)
    report=dict(passed=True,jobid=stage_ids[0],jobids=stage_ids,results=retained,
                totalRead=sum(x['read'] for x in retained),totalStored=sum(x['stored'] for x in retained),
                numberOfInputFiles=len(expected),numberOfOutputFiles=len(retained))
    save(farm.W/label/'reconciled.json',report)
    return report
