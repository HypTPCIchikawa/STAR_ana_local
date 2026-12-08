import collections
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile
import yaml

d=Path(__file__).resolve().parent
w=d.parent
r,m=map(Path,sys.argv[1:])
g=r/'rootfile/femto_lambda_tree_grouped_merge_20261118_001'
snapshot=g/'source_snapshot_final.json'
assignment=g/'grouping_analysis/computed_final_run_cohorts/groups_20/assignment.json'
raw=json.loads(snapshot.read_text())
jobid=raw['jobid']
a=list((r/'job/run/runmeta').glob(f'sums_artifacts_*_{jobid}.tar.gz'))
assert len(a)==1
archive=a[0]
groups=json.loads(assignment.read_text())['groups']
ordered={e['path']:e for e in raw['paths']}
assert len(groups)==20 and len(ordered)==4024
picos=collections.Counter()
covered=collections.Counter()
manifest={}
with tarfile.open(archive,'r:gz') as files:
    for i,gp in enumerate(groups):
        assert gp['group']==f'group_{i:02}'
        tasks=[]
        directory=d/'shards'/f'{i:02}'
        directory.mkdir()
        for j,root in enumerate(gp['inputs']):
            row=ordered[root]
            source=Path(row['sourceList']).name
            f=files.extractfile(source)
            assert f is not None,source
            items=[x.split()[0] for x in f.read().decode().splitlines() if x.strip()]
            assert 0<len(items)<=19 and all(p.startswith('root://') for p in items),source
            assert all(re.search(r'/st_physics_\d+_raw_\d+\.picoDst\.root$',p) for p in items),source
            picos.update(items)
            covered[root]+=1
            path=directory/f'{j:03}.list'
            path.write_text(''.join(p+'\n' for p in items))
            tasks.append(dict(index=j,oldIndex=row['subjob'],inputList=str(path),
                              files=len(items),read=row['inputEventsFromCompletionLog'],
                              stored=row['acceptedEventsFromCompletionLog']))
        assert sum(task['read'] for task in tasks)==gp['inputEvents']
        assert sum(task['stored'] for task in tasks)==gp['acceptedEvents']
        manifest[str(i)]={'label':gp['group'],'tasks':tasks,'inputEvents':gp['inputEvents'],
                          'storedEvents':gp['acceptedEvents'],'originalTreeBytes':gp['bytes']}
assert set(covered)==set(ordered) and set(covered.values())=={1}
assert len(picos)==72442 and set(picos.values())=={1}
er=r/'rootfile/epd_early81_20261124_001/producer_recovery_002/validated_producer.json'
early={z for sub in json.loads(er.read_text())['results'] for z in sub['inputs']}
assert len(early)==7925
assert not {Path(z).name for z in early}&{Path(z).name for z in picos}
config={}
for cut in ('moderate','imp5'):
    config[cut]={}
    for mode in ('write','replay'):
        stem=f'auau3p85_anaFemtoLambda_4He_tree_method6_{cut}_{mode}'
        source=m/'config/mainconf'/f'main_{stem}.yaml'
        content=yaml.safe_load(source.read_text())
        content['eventPlane']='event_plane/lambda_he4_xialei_epd8.yaml'
        path=w/'configs_mass/config/mainconf'/f'main_mass_{cut}_{mode}_old.yaml'
        assert all((path.parent.parent/p).is_file() for p in content.values())
        with path.open('x') as f:
            yaml.safe_dump(content,f,sort_keys=False)
        config[cut][mode]=str(path)
p=(d/'shards/00/000.list').read_text().splitlines()[0]
(d/'pilot/pico.list').write_text(p+'\n')
summary=dict(producerJob=jobid, archive=str(archive), archiveSHA256=hashlib.sha256(archive.read_bytes()).hexdigest(),
             periodAssignment=str(assignment), files=len(picos), earlyFiles=len(early),
             read=sum(q['inputEvents'] for q in manifest.values()),
             stored=sum(q['storedEvents'] for q in manifest.values()),periods=manifest,configs=config)
(d/'manifest.json').write_text(json.dumps(summary,indent=2)+'\n')
print('MASS_INPUT_MANIFEST_VERIFIED',summary['files'],summary['read'],summary['stored'])
