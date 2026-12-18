"""Draw the full-statistics version of synthesis-PDF Fig. 17 (Method 6 CF, tight/moderate/Imp5, 0-60%, low k*)
and its companion panels, with the same gnuplot styles as the 2026-12-01 synthesis (draw_m6_reference.py).

Input: the output directory of compare_method6_cuts.py (cf_cut_comparison.tsv). Bins with CF = error = 0 (no
same-event pair) are written as NaN and not drawn, as in the synthesis.
Usage: python3 draw_fig17_fullstats.py <comparison_dir> <figure_dir>
"""
import csv
import os
import sys
from pathlib import Path

REFERENCE = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/'
                 'lambda_he4_legacy_20261207/lambda_he4_fullstats_synthesis_20261201/report/draw_m6_reference.py')


def main(comparison, figures):
    figures.mkdir(parents=True, exist_ok=True)
    rows = {}
    with (comparison / 'cf_cut_comparison.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            rows.setdefault((r['cut'], r['centrality']), []).append(r)

    def num(x):
        return 'NaN' if x in ('', 'None', None) else x

    for (cut, cent), points in rows.items():
        with (figures / f'cf_{cut}_{cent}.tsv').open('w') as f:
            for r in points:
                lo, hi = float(r['kMin']), float(r['kMax'])
                values = [num(r[k]) for k in ('CF', 'error', 'errorOverTight', 'deltaVsTight', 'pairedPeriodJackknife')]
                if values[0] != 'NaN' and float(values[0]) == 0 and float(values[1]) == 0:
                    values = ['NaN'] * 5
                f.write('\t'.join([repr(lo), repr(hi), repr((lo + hi) / 2), *values]) + '\n')

    source = REFERENCE.read_text()
    definitions = source.split("\nmass('inclusive'")[0]      # style and panel functions only
    namespace = {}
    os.chdir(figures)
    exec(compile(definitions, str(REFERENCE), 'exec'), namespace)
    script, cf, labels = namespace['script'], namespace['cf'], namespace['LABELS']
    script('fig17_cf_060_low_fullstats', cf('c00_60', 0, .3), height=2.96)
    script('fig17_cf_060_low_checks_fullstats',
           'set multiplot layout 1,2 margins .095,.982,.195,.91 spacing .114,.10\n' +
           cf('c00_60', 0, .3, True, 'Cut shift', 'delta') +
           cf('c00_60', 0, .3, False, 'Statistical error ratio', 'ratio') + '\nunset multiplot', height=2.28)
    script('fig17_cf_060_full_fullstats', cf('c00_60', 0, 1), height=2.95)
    body = ['set multiplot layout 3,2 margins .084,.982,.075,.963 spacing .095,.092']
    for cent in tuple(labels)[1:]:
        body += [cf(cent, 0, .3, cent == 'c00_10', labels[cent] + '   |   low k*'),
                 cf(cent, 0, 1, False, labels[cent] + '   |   full range')]
    body.append('unset multiplot')
    script('fig17_cf_centralities_fullstats', '\n'.join(body), height=7.15)
    print('FIG17_FULLSTATS_PASS')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve())
