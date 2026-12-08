import csv
import hashlib
import json
from pathlib import Path
import sys
import yaml

work=Path(__file__).resolve().parent
repo,m6=map(Path,sys.argv[1:])
early=repo/'rootfile/epd_early81_20261124_001'
cohort=early/'cohort_cf_001'
oldtrees=repo/'rootfile/auau3p85_anaFemtoLambda_4He_tree/run_periods20261118_001/grouped_roots.list'
earlytrees=early/'period_trees/periods.list'
def read(p):
    return yaml.safe_load(p.read_text())
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):
            h.update(b)
    return h.hexdigest()
def staged_links(dest,base):
    for child in (base/'config').iterdir():
        if child.name!='mainconf' and not (dest/child.name).exists():
            (dest/child.name).symlink_to(child)
def paths(path,size):
    out=list(map(Path,path.read_text().splitlines()))
    assert len(set(out))==len(out)==size and all(p.is_file() for p in out)
    return out
def entries(path):
    with path.open() as f:
        return [int(x['savedEvents']) for x in csv.DictReader(f,delimiter='\t')]
def config(where,orig,plane,name):
    dest=work/where/'config'
    baserepo=repo if where=='configs_ep' else m6
    staged_links(dest,baserepo)
    main=read(orig)
    for p in main.values():
        assert (baserepo/'config'/p).is_file(),p
    assert (dest/plane).is_file(), plane
    main['eventPlane']=plane
    out=dest/'mainconf'/f'main_{name}.yaml'
    with out.open('x') as f:
        yaml.safe_dump(main,f,sort_keys=False)
    for p in main.values():
        assert (dest/p).is_file(),p
    return out

old=paths(oldtrees,20)
early_paths=paths(earlytrees,3)
oldn,earlyn=entries(cohort/'old8.periods.tsv'),entries(cohort/'early8.periods.tsv')
assert sum(oldn)==1819447887 and sum(earlyn)==234155998
campaign=repo/'rootfile/femto_lambda_ep_merging_systematics_20261120_001'
matrix=json.loads((campaign/'cases.json').read_text())
earlyconf=read(repo/'config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_early81EP8Mix100.yaml')
tasks=[]
for case in matrix['cases']:
    name=case['caseId']
    if name in ('ep1_mergingOff','ep8_mergingOff'):
        continue
    main=config('configs_ep',repo/case['mainconf'],earlyconf['eventPlane'],name)
    for i,(src,n) in enumerate(zip(early_paths,earlyn)):
        tasks.append((f'{name}_early_{i:02}',repo,main,src,n))
orig=m6/'config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_tight_replay.yaml'
main=config('configs_mass',orig,'event_plane/lambda_he4_xialei_epd8.yaml','mass_tight_old')
for i,(src,n) in enumerate(zip(old,oldn)):
    tasks.append((f'mass_tight_old_{i:02}',m6,main,src,n))
assert len(tasks)==38
manifest=[]
for key,p,c,src,n in tasks:
    st=src.stat()
    manifest.append(dict(id=key,project=str(p),config=str(c),root=str(src),n=n,
                         bytes=st.st_size,mtime_ns=st.st_mtime_ns,configSha256=sha(c)))
(work/'replay/input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
with (work/'replay/queue.tsv').open('x') as f:
    for key,p,c,src,n in tasks:
        print(key,p,c,src,n,file=f)
print('REPLAY_PREPARED',len(tasks))
