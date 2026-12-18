"""Compare CF and paired-period jackknife errors for Lambda cut choices."""
import argparse
import csv
import json
import math
from pathlib import Path
import statistics

import yaml

CUTS = ('tight', 'moderate', 'imp5')
FIELDS = ('cut', 'centrality', 'kMin', 'kMax', 'CF', 'error', 'errorOverTight',
          'deltaVsTight', 'pairedPeriodJackknife', 'deltaOverPairedPeriodJackknife')


def load(path):
    return json.loads(path.read_text())


def estimate(entry):
    value = entry['cf']
    return (None, None) if value is None else (value['value'], value['error'])


def compare(inputs, output, window):
    central = {cut: load(inputs / cut / 'all' / 'method6.json') for cut in CUTS}
    periods = {
        cut: {path.name for path in (inputs / cut).glob('omit_period_*') if path.is_dir()}
        for cut in CUTS
    }
    common = periods['tight']
    if len(common) < 2 or any(names != common for names in periods.values()):
        raise ValueError('Each cut needs the same two or more leave-one-period-out results.')
    jackknife = {
        cut: [load(inputs / cut / name / 'method6.json') for name in sorted(common)]
        for cut in CUTS
    }
    groups = list(central['tight'])
    if not groups or any(list(central[cut]) != groups for cut in CUTS):
        raise ValueError('Centrality groups differ across the three cut profiles.')

    def row(cut, group, index):
        def point(result):
            return result[group]['integrated'] if index is None else result[group]['points'][index]

        value, error = estimate(point(central[cut]))
        reference, reference_error = estimate(point(central['tight']))
        ratio = None if error is None or not reference_error else error / reference_error
        difference = None if value is None or reference is None else value - reference
        paired = []
        for result, tight in zip(jackknife[cut], jackknife['tight']):
            x, _ = estimate(point(result))
            y, _ = estimate(point(tight))
            if x is not None and y is not None:
                paired.append(x - y)
        variation = None
        if len(paired) == len(common):
            mean = statistics.mean(paired)
            variation = math.sqrt((len(paired) - 1) / len(paired) *
                                  sum((value - mean)**2 for value in paired))
        pull = difference / variation if difference is not None and variation else None
        return value, error, ratio, difference, variation, pull

    def axis(result, group):
        return [(point['low'], point['high']) for point in result[group]['points']]

    for group in groups:
        ref = axis(central['tight'], group)
        for cut in CUTS:
            if any(axis(result, group) != ref for result in [central[cut], *jackknife[cut]]):
                raise ValueError(f'Inconsistent k* binning for {cut} {group}.')

    output.mkdir(parents=True)
    with (output / 'cf_cut_comparison.tsv').open('x') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(FIELDS)
        for group in groups:
            for cut in CUTS:
                for index, (low, high) in enumerate(axis(central[cut], group)):
                    writer.writerow([cut, group, low, high, *row(cut, group, index)])
    with (output / 'integrated_cf.tsv').open('x') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(FIELDS)
        for group in groups:
            for cut in CUTS:
                writer.writerow([cut, group, *window, *row(cut, group, None)])
    print(f'METHOD6_COMPARISON_PASS profiles={len(CUTS)} periods={len(common)} groups={len(groups)}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--settings', required=True, type=Path)
    args = parser.parse_args()
    window = yaml.safe_load(args.settings.read_text())['comparison_range']
    compare(args.inputs.resolve(strict=True), args.output.resolve(), window)
