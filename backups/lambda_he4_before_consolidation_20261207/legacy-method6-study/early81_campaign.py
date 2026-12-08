"""Matched Method6 comparison on the three fully recovered early-run periods."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys

import yaml

D = Path(__file__).resolve().parent
R = D.parents[1]
SOURCE = R.parent / 'star-analyzer/rootfile/epd_early81_20261124_001'
CAMPAIGN = D/'matched_early81'
sys.dont_write_bytecode = True
sys.path.insert(0,str(SOURCE))
import run_validated_physics as farm
import resume_method6_stage


def read(path):
    return json.loads(path.read_text())


def prepare():
    assert read(D/'pilot_state.json')['phase']=='complete'
    producer = read(SOURCE/'producer_recovery_002/validated_producer.json')
    groups = read(SOURCE/'period_trees/provenance.json')
    assert producer['numberOfInputFiles']==7925 and len(groups)==3
    by_root = {row['root']:row for row in producer['results']}
    paths = []
    for group in groups:
        rows = [by_root[path] for path in group['inputs']]
        group['pico'] = sorted(path for row in rows for path in row['inputs'])
        group['picoEvents'] = sum(row['read'] for row in rows)
        assert sum(row['stored'] for row in rows) == group['expectedEvents']
        assert Path(group['path']).stat().st_size==group['bytes']
        paths.extend(path for row in rows for path in row['inputs'])
    assert Counter(paths)==Counter(path for row in producer['results'] for path in row['inputs'])
    assert len(set(paths))==7925 and sum(g['expectedEvents'] for g in groups)==234155998
    assert len({p.split('/')[-2] for p in paths})==81
    specs=read(D/'pilot_results.json')
    size=sum(row['bytes'] for row in producer['results'])
    # Two retained producer sets and their period-hadd copies, based on measured pilot bytes.
    estimate=int(2*size*sum(specs[c]['producerBytes']/specs['tight']['producerBytes']
                            for c in ('moderate','imp5')))
    free=farm.quota()
    if estimate + 500000000000 > free:
        raise RuntimeError('The two retained producer sets would consume the current soft-quota reserve')
    CAMPAIGN.mkdir()
    (CAMPAIGN/'conditions.json').write_text(json.dumps(dict(
        groups=groups, pilotTreeBytes={k:v['producerBytes'] for k,v in specs.items()},
        extraRootBytesEstimate=estimate, initialSoftQuotaHeadroom=free),indent=2)+'\n')
    print('MATCHED_EARLY81_READY',estimate,free, [len(g['pico']) for g in groups])


def launch(cut, resume=False, check=False):
    cfg = read(D/'pilot_plan.json')[cut]
    plan = read(CAMPAIGN/'conditions.json')
    groups = plan['groups']
    folder = CAMPAIGN/cut
    if not resume:
        folder.mkdir()
    else:
        assert cut in ('moderate','imp5') and folder.is_dir()
    farm.R = farm.batch.R = R
    farm.W = farm.batch.W = folder
    farm.batch.RUN = R/'job/run'
    farm.CURRENT = folder/'state.json'
    resume_method6_stage.install_queue_retry(farm.batch)
    wf_name={}
    for stage in ('write','replay'):
        v=yaml.safe_load((R/cfg[stage]).read_text())
        wf_name[stage]=yaml.safe_load((R/'config'/v['analysis']).read_text())['analysis']['anaName']
    if check:
        loc, conf, frozen, jobid, native, _, _ = resume_method6_stage.inspect(
            farm,wf_name['write'],'m6Early81CleanP020261127',folder/'pico_0.list')
        print('RESUME_INPUT_VERIFIED',cut,jobid,len(native))
        return
    try:
        periods=[]
        for index,group in enumerate(groups):
            if cut=='tight':
                periods.append(group['path'])
                continue
            label=f'm6Early81CleanP{index}20261127'
            pico=folder/f'pico_{index}.list'
            if resume and index==0:
                assert pico.read_text().splitlines()==group['pico']
                assert not (folder/'period_0.root').exists()
                previous=read(farm.CURRENT)
                receipt=read(folder/label/'native_inputs.json')
                assert previous['jobid']==receipt['jobid']
                assert previous.get('failedPhase')=='waiting_'+label
            else:
                pico.write_text(''.join(p+'\n' for p in group['pico']))
            production=resume_method6_stage.recover_period(farm,wf_name['write'],label,pico,
                                                            19 if index==0 else 8)
            assert production['passed'] and production['totalRead']==group['picoEvents']
            assert production['totalStored']==group['expectedEvents']
            target=folder/f'period_{index}.root'
            inputs=[row['root'] for row in sorted(production['results'],key=lambda row:min(row['inputs']))]
            farm.state('merging_matched_period',period=index,sourceJob=production['jobid'])
            farm.quota()
            with (folder/f'hadd_{index}.log').open('x') as log:
                subprocess.run(['bash','script/singularity_root_batch.sh',cfg['replay'],
                                'hadd',str(target),*inputs],cwd=R,stdout=log,
                               stderr=subprocess.STDOUT,check=True)
            assert target.stat().st_size>1000
            periods.append(str(target))
        expected=dict(zip(periods,[g['expectedEvents'] for g in groups]))
        listing=folder/'periods.list'
        listing.write_text(''.join(p+'\n' for p in periods))
        replay=farm.submit_stage(wf_name['replay'],'m6Early81CleanReplay20261127',listing,1,65536,1/24.,True)
        assert replay['passed'] and {v['inputs'][0]:v['read'] for v in replay['results']}==expected
        farm.state('fitting_method6_purity',jobid=replay['jobid'])
        outputs=[row['root'] for row in replay['results']]
        for held in (None,0,1,2):
            label='all' if held is None else f'omit_period_{held}'
            manifest=folder/f'{label}.list'
            manifest.write_text(''.join(u+'\n' for j,u in enumerate(outputs) if j != held))
            subprocess.run([sys.executable,str(D/'analyze_method6.py'),cfg['replay'],str(manifest),
                            str(folder/label)],cwd=R,check=True)
        farm.state('complete_verified',jobid=replay['jobid'],cf=str(folder/'all'/'cf.tsv'))
    except Exception as exc:
        previous=farm.load(farm.CURRENT)
        farm.state('attention_required',failedPhase=previous.get('phase'),jobid=previous.get('jobid'),
                   error=repr(exc))
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task',choices=('prepare','tight','moderate','imp5'))
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    if args.task=='prepare':
        assert not args.resume and not args.check
        prepare()
    else:
        assert not args.check or args.resume
        launch(args.task,args.resume,args.check)
