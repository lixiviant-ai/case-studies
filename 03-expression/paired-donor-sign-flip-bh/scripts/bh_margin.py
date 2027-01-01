"""Audit an ordinary, unweighted BH family locally. Python 3.10+, no dependencies.
Use the complete family, with a raw p column, one row per tested hypothesis.
Decimal and fraction strings are exact as submitted. No missing values allowed.
"""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import sys


def audit(probs, alpha=F(1, 20)):
    counts = Counter(map(F, probs))
    m = sum(counts.values())
    if not m or min(counts) < 0 or max(counts) > 1 or not 0 < alpha < 1:
        raise ValueError('Require at least one p in [0,1] and 0 < alpha < 1')
    k = cut = 0
    rows = []
    for p, n in sorted(counts.items()):
        k += n
        need = ceil(m*p/alpha)
        if k >= need:
            cut = k
        rows.append(dict(p=str(p), tied=n, cumulative=k, required=need, margin=k-need,
                         qualifies_here=int(k>=need)))
    adjusted = F(1)
    for r in reversed(rows):
        adjusted = min(adjusted, m*F(r['p'])/r['cumulative'])
        r['adjusted_fraction'] = str(adjusted)
        r['adjusted_decimal'] = format(float(adjusted), '.12g')
        r['rejected_by_BH'] = int(r['cumulative'] <= cut)
    return cut, rows


def read_ps(path, col='p'):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        src = csv.reader(f)
        header = next(src, [])
        if header.count(col) != 1:
            raise ValueError(f'Expected one column named {col!r}.')
        i = header.index(col)
        for line, row in enumerate(src, 2):
            if len(row) != len(header):
                raise ValueError(f'Missing or extra field at line {line}.')
            try:
                p = F(row[i].strip())
                if not 0 <= p <= 1:
                    raise ValueError
            except (ValueError, ZeroDivisionError) as err:
                raise ValueError(f'Invalid raw p at line {line}.') from err
            yield p


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv_path')
    parser.add_argument('--column', default='p')
    parser.add_argument('--alpha', type=F, default=F(1,20))
    parser.add_argument('--expected-m', type=int)
    args = parser.parse_args()
    try:
        ps = list(read_ps(args.csv_path, args.column))
        if args.expected_m is not None and len(ps) != args.expected_m:
            raise ValueError(f'Found {len(ps)} tests. Expected {args.expected_m}.')
        k, report = audit(ps, args.alpha)
    except (OSError, ValueError, csv.Error) as e:
        parser.error(str(e))
    print(f'BH calls = {k} / {len(ps)}', file=sys.stderr)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(report[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(report)
