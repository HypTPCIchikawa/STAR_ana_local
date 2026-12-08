import csv
import json
import sys
from pathlib import Path

w=Path(__file__).resolve().parent
c=w.parent
r=Path(sys.argv[1])
scope=sys.argv[2]
root=r/'rootfile'
coh=root/'epd_early81_20261124_001/cohort_cf_001'
m=root/'femto_lambda_ep_merging_systematics_20261120_001/aggregate_watch_001/cf_comparison'

def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def add(rows,name,tag,ep,cut,src,n):
    assert Path(src).is_file(),src
    rows.append((name,tag,int(ep),int(cut),int(n),str(src)))

rows=[]
# EP8 off has the compatible yLab/plane QA and is the published cohort input.
for tag,levels in [('old',(8,)),('early',(1,8) if scope=='full' else (8,))]:
    for ep in levels:
        for x in read(coh/f'{tag}{ep}.periods.tsv'):
            add(rows,f'ep{ep}_mergingOff',tag,ep,0,x['path'],x['savedEvents'])

if scope=='full':
    for line in (m/'extraction_plan.tsv').read_text().splitlines():
        case,ep,cut,baseline,period,n,src,inputroot=line.split('\t')
        if case!='ep8_mergingOff':
            add(rows,case,'old',ep,cut,inputroot,n)
    for spec in json.loads((c/'replay/input_manifest.json').read_text()):
        if spec['id'].startswith('mass_'):
            continue
        case=spec['id'].split('_early_')[0]
        ep=int(case.split('_')[0][2:])
        f=c/'replay/outputs'/f'{spec["id"]}.root'
        add(rows,case,'early',ep,case.endswith('On'),f,spec['n'])
    assert len(rows)==8*23,len(rows)
else:
    assert len(rows)==23,len(rows)

with (w/f'{scope}.plan').open('w') as f:
    for case in rows:
        print(*case,sep='\t',file=f)
print('REPORT_PLAN_PASS',scope,len(rows))
