"""Compare Method6 precision and matched shifts for the three cut profiles."""
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import statistics
import time

BASE = Path(__file__).resolve().parent/'matched_early81'
CUTS = ('tight','moderate','imp5')
FIELDS = ('cut','centrality','kMin','kMax','CF','error','errorOverTight','deltaVsTight',
          'pairedPeriodJackknife','deltaOverPairedPeriodJackknife')


def load(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def state(phase, **fields):
    p = BASE/'comparison_state.json'
    temp = p.with_suffix('.tmp')
    temp.write_text(json.dumps(dict(phase=phase,checkedUTC=datetime.now(timezone.utc).isoformat(),**fields),
                              indent=2)+'\n')
    temp.replace(p)


def estimate(entry):
    value = entry['cf']
    return (None,None) if value is None else (value['value'],value['error'])


def compare():
    data = {cut:load(BASE/cut/'all/method6.json') for cut in CUTS}
    jackknife = {cut:[load(BASE/cut/f'omit_period_{k}'/'method6.json') for k in range(3)]
                 for cut in CUTS}
    sets = list(data['tight'])
    assert sets and all(list(data[cut])==sets for cut in CUTS)

    def row(cut,cent,index):
        def select(group):
            return group['integrated'] if index is None else group['points'][index]
        v, err = estimate(select(data[cut][cent]))
        b, be = estimate(select(data['tight'][cent]))
        relative_error = None if err is None or be is None or be<=0 else err/be
        diff = None if v is None or b is None else v-b
        paired = []
        for branch,reference in zip(jackknife[cut],jackknife['tight']):
            x,_=estimate(select(branch[cent]))
            y,_=estimate(select(reference[cent]))
            if x is not None and y is not None:
                paired.append(x-y)
        scaled = None
        if len(paired)==3:
            mean = statistics.mean(paired)
            scaled = math.sqrt(2/3*sum((x-mean)**2 for x in paired))
        pull = diff/scaled if diff is not None and scaled else None
        return v,err,relative_error,diff,scaled,pull

    with (BASE/'cf_cut_comparison.tsv').open('w') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(FIELDS)
        for cent in sets:
            ref = data['tight'][cent]['points']
            for cut in CUTS:
                points = data[cut][cent]['points']
                assert [(p['low'],p['high']) for p in points] == [(p['low'],p['high']) for p in ref]
                for i,p in enumerate(points):
                    out.writerow([cut,cent,p['low'],p['high'],*row(cut,cent,i)])

    with (BASE/'integrated_0p0_0p3.tsv').open('w') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(FIELDS)
        for cent in sets:
            for cut in CUTS:
                out.writerow([cut,cent,0,.3,*row(cut,cent,None)])

    table=[]
    for cut in CUTS:
        v,err,r,delta,jk,_=row(cut,'c00_60',None)
        def show(x):
            return 'NA' if x is None else f'{x:.4f}'
        table.append('| '+' | '.join([cut,show(v),show(err),show(r),show(delta),show(jk)])+' |')
    (BASE/'results_ja.md').write_text('''# 3.85 GeV Λ–⁴He Method6 cut比較

初期81 runの同一7,925 PicoDstを対応させた。EP8、混合深度100、⁴Heの YLab < −0.5、規格化0.4–0.5 GeV/c。MEの滑動fitで求めた50 MeV/c幅の純度をSEとMEに共有し、5 MeV/c幅への適用後に20 MeV/cへ合算した。

## 0–60%、積分 0 ≤ k* < 0.3 GeV/c

| Λ cut | CF | 計数・純度fit誤差 | 現行に対する誤差比 | CF差 | 期間対応ジャックナイフ |
|---|---:|---:|---:|---:|---:|
'''+ '\n'.join(table) + '''

差は各選択から現行cutを引いた値。3期間の同じ期間を両cutから一つずつ除いた差のばらつきで、共有データの相関に対する感度を見た。期間数が3のため、この誤差だけで中心値の一致を確定しない。

共有純度は同じ純度セル内の規格化前のSE/ME比で相殺する。20 MeV/c集約と規格化では影響が残る。se_me_purity_check.tsv に独立fitのSE・ME純度を保存した。欠測は質量fit、純度または規格化の有効性を満たさなかった区間を示す。
''')
    usable = {cut:sum(p['cf'] is not None for p in data[cut]['c00_60']['points']) for cut in CUTS}
    state('complete_verified',table=str(BASE/'cf_cut_comparison.tsv'),validPoints0_60=usable)


if __name__=='__main__':
    try:
        while True:
            stages={cut:load(BASE/cut/'state.json') for cut in CUTS}
            if all(v.get('phase')=='complete_verified' for v in stages.values()):
                compare()
                break
            if any(v.get('phase')=='attention_required' for v in stages.values()):
                state('attention_required',profiles=stages)
                break
            state('waiting_for_profiles',profiles=stages)
            time.sleep(60)
    except Exception as error:
        state('attention_required',error=repr(error))
        raise
