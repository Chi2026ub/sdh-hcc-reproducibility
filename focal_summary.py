"""Count sign transitions directly from paired RNA and protein tissue values."""
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import argparse


def signed_change(pair, source):
    x = [float(pair[t, g][source]) for t, g in [('T', 'C'), ('N', 'C'), ('T', 'D'), ('N', 'D')]]
    if not all(map(math.isfinite, x)):
        raise ValueError('Non-finite tissue value')
    v = (x[0] - x[1]) - (x[2] - x[3])
    return int(v > 1e-12) - int(v < -1e-12)


def aggregate(path):
    cases = defaultdict(dict)
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            pair = cases[row['pdc_case_id']]
            key = row['tissue'], row['gene']
            if key in pair:
                raise ValueError('Repeated tissue and gene')
            pair[key] = row
    counts = Counter()
    for pair in cases.values():
        if len(pair) != 8:
            raise ValueError('Incomplete case')
        r = signed_change(pair, 'RNA')
        a = signed_change(pair, 'CDAP')
        counts['paired'] += 1
        counts['RNA_positive'] += r > 0
        counts['CDAP_positive'] += a > 0
        counts['opposite'] += r * a < 0
        if any(row['MaxQuant'] in ('', 'NA') for row in pair.values()):
            continue
        b = signed_change(pair, 'MaxQuant')
        u = signed_change(pair, 'unshared')
        counts['complete'] += 1
        counts['switched'] += a * b < 0
        counts['lost'] += r * a < 0 and r * b >= 0
        counts['gained'] += r * b < 0 and r * a >= 0
        counts['all_vs_unshared_changed'] += u != a
        counts['ties'] += 0 in (r, a, b)
    return dict(counts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paired_values', type=Path, help='Output of extract_pairs.py')
    print(json.dumps(aggregate(parser.parse_args().paired_values), indent=2))
