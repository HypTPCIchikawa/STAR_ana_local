"""Notify the established recipient once after the verified report is published."""
import argparse
from datetime import datetime
from email.message import EmailMessage
from email.policy import SMTP
from email.utils import format_datetime, make_msgid
import fcntl
import getpass
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import sys
import tempfile
import time

REPORT=Path(__file__).resolve().parent

def read(path):
    return json.loads(path.read_text())

def condition(state,pdf):
    if state.get('phase')!='complete_verified':
        return False
    if state.get('figures')!=20 or state.get('pdf')!=str(pdf):
        return False
    if not re.fullmatch(r'[0-9a-f]{64}',str(state.get('sha256',''))) or not pdf.is_file():
        return False
    content=pdf.read_bytes()
    return content.startswith(b'%PDF-') and hashlib.sha256(content).hexdigest()==state['sha256']

def message(recipient):
    result=EmailMessage(policy=SMTP)
    result['From']=f'{getpass.getuser()}@{socket.getfqdn()}'
    result['To']=recipient
    result['Date']=format_datetime(datetime.now().astimezone())
    result['Message-ID']=make_msgid()
    result['Subject']='[STAR解析 完了] 3.85 GeV Λ–⁴He 全統計版'
    result.set_content('3.85 GeVのΛ–⁴He解析で、全統計版の全20図の検証と日本語PDFの差し替えが完了しました。\n'
                       '詳細はこのチャットをご確認ください。\n')
    return result

def test():
    with tempfile.TemporaryDirectory(prefix='full_stats_mail_check_') as directory:
        p=Path(directory)/'candidate.pdf'
        p.write_bytes(b'%PDF-test-only')
        good=dict(phase='complete_verified',figures=20,pdf=str(p),
                  sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        assert condition(good,p)
        assert not condition(dict(good,phase='waiting_for_replay'),p)
        assert not condition(dict(good,phase='attention_required'),p)
        assert not condition(dict(good,figures=19),p)
        assert not condition(dict(good,sha256='0'*64),p)
        assert not condition(dict(good,pdf='/tmp/other.pdf'),p)

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('repo',type=Path)
    cli.add_argument('previous_receipt',type=Path)
    cli.add_argument('pdf',type=Path)
    cli.add_argument('--check',action='store_true')
    a=cli.parse_args()
    sys.path.insert(0,str(a.repo/'script'))
    from watch_job_notify import save_json, send_once
    previous=read(a.previous_receipt)
    recipient=previous['email']
    assert previous['mailStatus']=='accepted_by_local_sendmail'
    assert re.fullmatch(r'[^\s<>@]+@[^\s<>@]+',recipient)
    assert os.access('/usr/sbin/sendmail',os.X_OK)
    assert a.pdf.is_file()
    state=REPORT/'state.json'
    latest=read(state)
    test()
    message(recipient).as_bytes()
    if a.check:
        print('REPORT_MAIL_CHECK_PASS',latest['phase'],'trigger=',condition(latest,a.pdf),flush=True)
        return
    receipt=REPORT/'completion_mail'
    local_iso=lambda:datetime.now().astimezone().isoformat()
    with (receipt/'watcher.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert all(not (receipt/f).exists() for f in ('delivery_attempt.json','sent.json'))
        save_json(receipt/'startup.json',dict(startedAt=local_iso(),pid=os.getpid(),
                  condition='complete_verified + 20 figures + published PDF and matching SHA256',
                  reportState=str(state),recipientSource=str(a.previous_receipt)))
        while True:
            latest=read(state)
            ready=condition(latest,a.pdf)
            info=dict(checkedAt=local_iso(),reportPhase=latest['phase'],ready=ready,pdf=str(a.pdf))
            save_json(receipt/'status.json',info)
            if ready:
                info.update(pdfSHA256=latest['sha256'],figures=20)
                send_once(receipt,message(recipient),info,recipient)
                print('REPORT_MAIL_ACCEPTED_BY_LOCAL_SENDMAIL',flush=True)
                return
            time.sleep(45)

if __name__=='__main__':
    main()
