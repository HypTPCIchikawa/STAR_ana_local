"""Prove the repaired submission bundle on one small real replay."""
from pathlib import Path
import json
import sys

from early81_campaign import D, R, farm, read

w=D/'farm_smoke'
w.mkdir()
farm.R=farm.batch.R=R
farm.W=farm.batch.W=w
farm.batch.RUN=R/'job/run'
farm.CURRENT=w/'state.json'
try:
    listing=w/'periods.list'
    listing.write_text(str(D/'tight/producer.root')+'\n')
    ans=farm.submit_stage('auau3p85_anaFemtoLambda_4He_tree_method6_tight_replay',
                           'm6CleanSmoke20261127',listing,1,8192,16,True)
    assert ans['passed'] and ans['totalRead']==13652 and ans['numberOfOutputFiles']==1
    farm.state('complete_verified',jobid=ans['jobid'],readEvents=ans['totalRead'])
except Exception as error:
    previous=read(farm.CURRENT) if farm.CURRENT.is_file() else {}
    farm.state('attention_required',jobid=previous.get('jobid'),failedPhase=previous.get('phase'),
               error=repr(error))
    raise
