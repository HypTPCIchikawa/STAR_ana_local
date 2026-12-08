"""Send one mail when the matched 81-run Method6 comparison validates."""
import argparse
import csv
import email.message
import email.policy
import email.utils
import fcntl
import getpass
import importlib.util
import json
import os
import re
import socket
from pathlib import Path
import time

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
B = D / 'matched_early81'
N = B / 'completion_mail'
REFERENCE = (ROOT.parent / 'star-analyzer/rootfile/epd_early81_20261124_001'
             / 'completion_notification_recovery_003/sent.json')
CUTS = {'tight', 'moderate', 'imp5'}


def read(path):
    return json.loads(path.read_text())


def delivery():
    spec = importlib.util.spec_from_file_location('method6_mail',ROOT/'script/watch_job_notify.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def verify_outputs(summary):
    table = B/'cf_cut_comparison.tsv'
    assert summary['table']==str(table) and set(summary['validPoints0_60'])==CUTS
    for cut in CUTS:
        s=read(B/cut/'state.json')
        assert s['phase']=='complete_verified' and re.fullmatch(r'[A-Fa-f0-9]{32}',s['jobid'])
        assert Path(s['cf'])==B/cut/'all/cf.tsv' and Path(s['cf']).is_file()
    for p,expected in ((table,600),(B/'integrated_0p0_0p3.tsv',12)):
        with p.open() as stream:
            rows=list(csv.DictReader(stream,delimiter='\t'))
        assert len(rows)==expected and {r['cut'] for r in rows}==CUTS
    assert (B/'results_ja.md').stat().st_size>0


def message(recipient, complete):
    msg=email.message.EmailMessage(policy=email.policy.SMTP)
    msg['From']=getpass.getuser()+'@'+socket.getfqdn()
    msg['To']=recipient
    msg['Date']=email.utils.formatdate(localtime=True)
    msg['Message-ID']=email.utils.make_msgid()
    msg['Subject']='[STAR解析 完了] 3.85 GeV Λ–⁴He Method6'
    stats=', '.join('{}: {}'.format(c,complete['validPoints0_60'][c])
                    for c in ('tight','moderate','imp5'))
    msg.set_content('初期81 runのΛ cut 3条件について、EP8再読とMethod6比較の集計を完了しました。\n'
                    '0–60%の有効CFビン数（'+stats+'）。\n'
                    '比較表と概要は次のファイルにあります。\n'+str(B/'results_ja.md')+'\n')
    return msg


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    original=read(REFERENCE)
    recipient=original['email']
    assert original['mailStatus']=='accepted_by_local_sendmail'
    assert re.fullmatch(r'[^\s<>@]+@[^\s<>@]+',recipient) and os.access('/usr/sbin/sendmail',os.X_OK)
    notifier=delivery()
    if args.check:
        current=read(B/'comparison_state.json')
        message(recipient,{'validPoints0_60':{cut:0 for cut in CUTS}}).as_bytes()
        print(json.dumps(dict(checked=True, currentPhase=current['phase'],
                              sendOnlyAfter='complete_verified', mailSent=False)))
        return
    N.mkdir(exist_ok=True)
    with (N/'watcher.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not any((N/x).exists() for x in ('delivery_attempt.json','sent.json'))
        notifier.save_json(N/'startup.json',dict(pid=os.getpid(),host=socket.getfqdn(),
                                                startedAt=notifier.now(),recipient=recipient,
                                                phaseRequired='complete_verified'))
        while True:
            progress=read(B/'comparison_state.json')
            status=dict(checkedAt=notifier.now(),phase=progress['phase'],processPid=os.getpid())
            notifier.save_json(N/'status.json',status)
            if progress['phase']=='complete_verified':
                verify_outputs(progress)
                notifier.send_once(N,message(recipient,progress),status,recipient)
                print('Method6 completion mail accepted by local sendmail',flush=True)
                return
            time.sleep(60)


if __name__=='__main__':
    main()
