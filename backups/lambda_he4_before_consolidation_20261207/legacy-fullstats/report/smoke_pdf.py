import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

d=Path(__file__).resolve().parent
old=Path(sys.argv[1])
ready=d/'ready'
reference=json.loads((ready/'raw_metrics.json').read_text())
reference['ep']={str(ep):{'off':reference['Y'][0],'on':reference['Y'][0]}
                 for ep in (1,8,16,32)}
reference['cohort']={f'{tag}_{ep}':[reference['Y'][1]['high']]*3
                    for tag in ('low','high') for ep in (1,8)}
method={c:{'c00_60':{'low':[1.0,.03,1,0,.02],'firstSE':0,'missing':[]}}
        for c in ('tight','moderate','imp5')}
with tempfile.TemporaryDirectory(prefix='he4_full_report_build_test_') as name:
    tmp=Path(name)
    for p in old.glob('*.pdf'):
        shutil.copy2(p,tmp/p.name)
    for p in ready.glob('*.pdf'):
        shutil.copy2(p,tmp/p.name)
    (tmp/'raw_metrics.json').write_text(json.dumps(reference))
    (tmp/'method6_metrics.json').write_text(json.dumps(method))
    (tmp/'invariant_mass_metrics.json').write_text('{}')
    subprocess.run([sys.executable,str(d/'compose_full.py'),str(tmp)],check=True)
    tex='lambda_he4_cf_synthesis_fullstats_ja.tex'
    with (d/'smoke_tex.log').open('w') as log:
        subprocess.run(['xelatex','-interaction=nonstopmode','-halt-on-error',tex],cwd=tmp,
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    pdf=tmp/tex.replace('.tex','.pdf')
    text=tmp/'audit.txt'
    subprocess.run(['gs','-q','-dBATCH','-dNOPAUSE','-sDEVICE=txtwrite',
                    f'-sOutputFile={text}',str(pdf)],check=True)
    data=text.read_text()
    for i in range(1,21):
        assert re.search(r'図\s*'+str(i)+r'(?!\d)',data),i
    print('TWENTY_FIGURE_LAYOUT_SMOKE_PASS')
