"""Run the three cut configurations on the same fully recovered PicoDst."""
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import subprocess
import sys

D = Path(__file__).resolve().parent
R = D.parents[1]
source = R.parent / 'star-analyzer/rootfile/epd_early81_20261124_001/producer_recovery_001/44/st_physics_22121049_raw_6000025.picoDst.root'
state_path = D/'pilot_state.json'


def state(phase, **fields):
    temp = state_path.with_suffix('.tmp')
    temp.write_text(json.dumps(dict(phase=phase,checkedUTC=datetime.now(timezone.utc).isoformat(),**fields),
                               indent=2)+'\n')
    temp.replace(state_path)


def stage(config,input_path,output,tag,log):
    with log.open('x') as dest:
        subprocess.run(['/bin/bash','script/singularity_run_anaFemtoLambda_4He_tree.sh',
                        config,str(input_path),str(output),tag,'-1'],
                       cwd=R,stdout=dest,stderr=subprocess.STDOUT,check=True,timeout=900)
    assert output.stat().st_size > 1000, output
    return log.read_text(errors='replace')


def main():
    assert source.is_file() and source.stat().st_size == 486954933
    plan=json.loads((D/'pilot_plan.json').read_text())
    results={}
    for cut, cfg in plan.items():
        sub=D/cut
        sub.mkdir()
        reco=sub/'producer.root'
        tag='method6_'+cut
        state('producer',profile=cut,completed=list(results))
        log=stage(cfg['write'],source,reco,tag,sub/'producer.log')
        marker=re.search(r'FemtoLambda job='+tag+r' requested=14273 completed=14273 reconstructed=(\d+) status=0',log)
        lambdas=re.search(r'\[StFemtoMaker Lambda\].*selectedLambda=(\d+)',log)
        assert marker and lambdas,sub
        saved=int(marker[1])
        assert saved==13652
        events=sub/'replay.root'
        state('replay',profile=cut,completed=list(results))
        log=stage(cfg['replay'],reco,events,tag+'_ep8',sub/'replay.log')
        marker=re.search(r'FemtoLambda tree replay job='+tag+r'_ep8 requested=(\d+) completed=(\d+) available=(\d+) status=0',log)
        assert marker and tuple(map(int,marker.groups()))==(saved,)*3,sub
        manifest=sub/'replay.list'
        manifest.write_text(str(events)+'\n')
        state('method6_fit',profile=cut,completed=list(results))
        check=subprocess.run([sys.executable,str(D/'analyze_method6.py'),cfg['replay'],
                              str(manifest),str(sub/'method6')],cwd=R,timeout=600)
        assert check.returncode==0,sub
        receipt=json.loads((sub/'method6/method6.json').read_text())
        results[cut]=dict(picoEvents=14273,savedEvents=saved,selectedLambda=int(lambdas[1]),
                          producerBytes=reco.stat().st_size,
                          validNorm={k:v['normalization']['valid'] for k,v in receipt.items()})
        (D/'pilot_results.json').write_text(json.dumps(results,indent=2)+'\n')
    state('complete',results=results)


if __name__=='__main__':
    try:
        main()
    except Exception as error:
        previous=json.loads(state_path.read_text()) if state_path.exists() else {}
        state('attention_required',previous=previous,error=repr(error))
        raise
