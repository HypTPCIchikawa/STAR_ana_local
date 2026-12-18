"""Use the existing Method6 mass fitter and error model for strict low-Y pairs."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

import yaml

D = Path(__file__).resolve().parent


def call(repo, config, macro, args, log, check):
    expression = str(macro) + '+(' + ','.join(json.dumps(a) for a in args) + ')'
    with log.open('x') as out:
        subprocess.run(['bash','script/singularity_root_batch.sh',str(config),'root4star',
                        '-l','-b','-q',expression],cwd=repo,stdout=out,stderr=subprocess.STDOUT,check=True)
    assert check in log.read_text(errors='replace'), log


def run(repo, config, manifest, output, settings_path):
    reference = repo / 'star_local' / 'snapshots' / 'tools' / 'kfparticle_summary'
    sys.path.insert(0, str(reference))
    from compare_mass_halves import settings_text
    from method6_statistics import analyze_group

    output.mkdir(parents=True)
    (output/'macros').mkdir()
    for file in ('ExtractMassHalfCF.C','ExtractPurityFitReview.C'):
        shutil.copy2(reference/file,output/'macros'/file)
    projection = output/'macros/MakeLowYMethod6Input.C'
    shutil.copy2(D/'MakeLowYMethod6Input.C', projection)
    setup = yaml.safe_load(settings_path.read_text())
    maker = yaml.safe_load((repo/'config'/yaml.safe_load(config.read_text())['maker']).read_text())
    settings = output/'extract_settings.txt'
    settings.write_text(settings_text(maker,setup,setup['base']))
    source = output/'low_y_mass.root'
    call(repo, config,projection,[str(manifest),str(source)],
         output/'projection.log','LOW_Y_METHOD6_INPUT_PASS')
    call(repo, config,output/'macros/ExtractPurityFitReview.C',
         [str(source),str(output),str(settings),1.0],output/'fit.log','EXTRACT_PURITY_FIT_REVIEW_COMPLETE')
    fits = json.loads((output/'purity_fit_review.json').read_text())
    groups = {}
    purity_check = []
    for group in fits['groups']:
        results = analyze_group(group, fits['settings'], setup['base']['normalization'],
                                setup['base']['plot_x_range'], setup['comparison_range'])
        groups[group['id']] = results['methods']['method6']
        check = results['methods']['method5']['purity']
        for i,(same,mixed) in enumerate(zip(check['SE'],check['ME'])):
            purity_check.append([group['id'],check['edges'][i],check['edges'][i+1],
                                 (same or {}).get('value'),(same or {}).get('error'),
                                 (mixed or {}).get('value'),(mixed or {}).get('error')])
    with (output/'se_me_purity_check.tsv').open('w') as f:
        table=csv.writer(f, delimiter='\t')
        table.writerow(['centrality','kMin','kMax','SEpurity','SEerr','MEpurity','MEerr'])
        table.writerows(purity_check)
    (output/'method6.json').write_text(json.dumps(groups,indent=2,allow_nan=False)+'\n')
    keys = ['centrality','kMin','kMax','CF','statisticalError','reason']
    with (output/'cf.tsv').open('w') as f:
        out = csv.writer(f, delimiter='\t')
        out.writerow(keys)
        for cent,value in groups.items():
            for point in value['points']:
                estimate = point['cf'] or {}
                out.writerow([cent, point['low'], point['high'],
                              estimate.get('value'),estimate.get('error'),point['reason'] or ''])
    print('METHOD6_ANALYSIS_PASS')


if __name__ == '__main__':
    arg = argparse.ArgumentParser(description=__doc__)
    for field in ('mainconf','manifest','output'):
        arg.add_argument(field,type=Path)
    arg.add_argument('--settings', required=True, type=Path, help='Method6 settings YAML')
    args=arg.parse_args()
    project = Path.cwd()
    if not (project/'script/singularity_root_batch.sh').is_file():
        arg.error('Run this command from the star-analyzer project root.')
    run(project, args.mainconf.resolve(strict=True), args.manifest.resolve(strict=True),
        args.output.resolve(), args.settings.resolve(strict=True))
