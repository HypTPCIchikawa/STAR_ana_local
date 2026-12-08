"""Record a successful full-statistics publication after fingerprint verification."""
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys

W=Path(sys.argv[1])
R=Path(sys.argv[2])
D=W/'report'
state=json.loads((D/'state.json').read_text())
pdf=Path(state['pdf'])
assert state['phase']=='complete_verified' and state['figures']==20
assert hashlib.sha256(pdf.read_bytes()).hexdigest()==state['sha256']
now=datetime.now().astimezone()
todo=R/'Todo/2026/12/01/README.md'
a=todo.read_text()
marker='全20図の全統計版を公開・検証した'
if marker not in a:
    title='## 合成PDFの全20図を全統計で更新する'
    assert a.count(title)==1
    head,mid=a.split(title,1)
    lines=mid.splitlines()
    for i,line in enumerate(lines):
        if line.startswith('## '):
            break
        if line.startswith('- [ ] **'):
            lines[i]=line.replace('- [ ]','- [x]',1)
    line=f'\n- [x] {marker}（{now:%Y-%m-%d %H:%M} 米東部時間）。[全統計版PDF]({pdf}) · [検証状態]({D}/state.json)\n'
    todo.write_text(head+title+'\n'.join(lines)+'\n'+line)
date=now.strftime('%Y%m%d')
note=R/'analysisnote'/date/f'summary{date}.md'
note.parent.mkdir(exist_ok=True)
if not note.is_file():
    note.write_text(f'# 解析ノート {now:%Y-%m-%d}\n')
if marker not in note.read_text():
    data=json.loads((D/'full/raw_metrics.json').read_text())
    m6=json.loads((D/'full/method6_metrics.json').read_text())
    msg=(f'\n---\n\n## Session update — {now:%H:%M} (local) / {now:%Y-%m-%d}\n\n'
         f'{marker}。PicoDst 80,367本・23取得期間。tight・moderate・Imp5を同じ入力で比較。'
         f'最終EP8の高k*（0.5–1.0 GeV/c）CFは全Y {data["Y"][0]["high"]["CF"]:.6f}、'
         f'⁴He低Y {data["Y"][1]["high"]["CF"]:.6f}。Method 6の低k*積分CFは'
         + '、'.join(c+' '+str(m6[c]['c00_60']['low'][0]) for c in ('tight','moderate','imp5'))
         + f'。図20点とPDF出力を検査。SHA256 `{state["sha256"]}`。\n\n'
         f'[更新PDF]({pdf}) · [全図の集計と出力]({D}/full) · [Todo]({todo})\n')
    with note.open('a') as f:
        f.write(msg)
print('FULL_STATS_PUBLICATION_RECORDED')
