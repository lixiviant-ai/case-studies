"""Conventional pandas check. Tested with non-yanked pandas 2.2.3 and NumPy 2.3.5 (also archived on pandas 2.3.3 / NumPy 2.4.0). No network or fits."""
import csv
import pandas as pd
import numpy as np
from pathlib import Path
root = Path(__file__).resolve().parent
count = root / 'raw/pasilla_gene_counts.tsv'
sheet = root / 'raw/pasilla_sample_annotation.csv'


def require(keys):
    if keys.isna().any() or not keys.is_unique or (keys == '').any() or (keys.str.strip() != keys).any():
        raise ValueError("Invalid or duplicate key")


def reconcile(cols, md):
    require(cols['sample_id'])
    require(md['sample_id'])
    pairs = cols.merge(md, on='sample_id', how='outer', validate='one_to_one', indicator=True)
    if not (pairs['_merge'] == 'both').all():
        raise ValueError("Investigate unmatched keys on both sides")
    pairs = pairs.sort_values('position', kind='stable').reset_index(drop=True)
    if pairs['sample_id'].tolist() != cols['sample_id'].tolist():
        raise ValueError("Column order was lost")
    return pairs.drop(columns='_merge')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    if not (count.is_file() and sheet.is_file()):
        raise FileNotFoundError(
            "Missing raw pasilla files. Run 'python -B fetch_pasilla.py' first to fetch and verify the pinned source files."
        )
    with count.open(newline='') as f:
        ids = next(csv.reader(f, delimiter='\t'))[1:]
    cols = pd.DataFrame({'sample_id': ids, 'position': range(len(ids))})
    md = pd.read_csv(sheet, dtype=str, keep_default_na=False)
    require(md['file'])
    # This rename applies only to the seven pinned pasilla observations.
    assert md['file'].str.endswith('fb').all() and len(md) == 7
    md['sample_id'] = md.file.str.removesuffix('fb')
    good = reconcile(cols, md)
    assert good.equals(reconcile(cols, md.sample(frac=1, random_state=123)))
    for bad in [md.iloc[:-1], pd.concat([md, md.iloc[[1]]]), md.assign(sample_id=[''] + ids[1:])]:
        try:
            reconcile(cols, bad)
        except (ValueError, pd.errors.MergeError):
            pass
        else:
            raise AssertionError("bad key accepted")
    x = pd.read_csv(count, sep='\t', index_col=0)
    assert x.columns.tolist() == ids and x.index.is_unique
    rates = x.div(x.sum(axis=0), axis=1) * 1e6
    keep = x.ge(10).sum(axis=1).ge(3)

    def effects(frame):
        t = frame.condition.eq('treated').to_numpy()
        a, b = rates.iloc[:, t].mean(axis=1), rates.iloc[:, ~t].mean(axis=1)
        diff = np.sign(a - b)
        return diff, diff * ((a >= 2 * b) | (b >= 2 * a))

    d, e = effects(good)
    p, q = effects(md)  # DELIBERATELY wrong positional labels
    ref = pd.read_csv(root / 'results/directions.csv', index_col=0)
    for val, key in [(d, 'id_direction'), (p, 'position_direction'), (e, 'id_twofold'), (q, 'position_twofold')]:
        assert val.index.equals(ref.index) and val.eq(ref[key]).all(), key
    print('pandas', pd.__version__, 'NumPy', np.__version__)
    print('Eligible, opposite, opposite and strong:', keep.sum(), (keep & (d * p < 0)).sum(), (keep & (e * q < 0)).sum())
    print('All 14,599 rows match. Scramble recovered. Three invalid joins stopped.')
