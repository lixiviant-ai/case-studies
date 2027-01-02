"""Local count-header check with optional comparison to another manifest.
No count rows are read. Inputs are never modified. Keep output private.
"""
import argparse, csv, gzip, json, sys, unicodedata
from pathlib import Path

def stream(path):
    lower = str(path).lower()
    ext = Path(lower.removesuffix('.gz')).suffix
    if ext not in {'.tsv', '.txt', '.csv'}:
        raise ValueError("Use CSV or tab-separated TSV/TXT, optionally gzip")
    opener = gzip.open if lower.endswith('.gz') else open
    return opener(path, 'rt', encoding='utf-8-sig', newline=''), (',' if ext == '.csv' else '\t')

def clean(s):
    if not s or s.strip() != s or any(unicodedata.category(c) in ('Cc','Cf') for c in s):
        raise ValueError("Missing, padded or invisible control characters in a required field")
    return s

def unique(items, label):
    if not items or len(set(items)) != len(items):
        raise ValueError("Empty list or duplicate " + label)

def header(path):
    f, sep = stream(path)
    with f:
        row = next(csv.reader(f, delimiter=sep, strict=True), [])
    if len(row) < 2:
        raise ValueError("Expected a feature column and at least one observation")
    for name in row[1:]:
        clean(name)
    unique(row, 'count header')
    return row[1:]

def sheet(path, key, fields):
    f, sep = stream(path)
    result = {}
    with f:
        rd = csv.reader(f, delimiter=sep, strict=True)
        names = [clean(x) for x in next(rd, [])]
        unique(names, 'metadata header')
        if not {key,*fields} <= set(names):
            raise ValueError("A requested metadata field is absent")
        for r in rd:
            if len(r) != len(names):
                raise ValueError("Wrong field count at metadata line " + str(rd.line_num))
            row = dict(zip(names, r))
            ident = clean(row[key])
            if ident in result:
                raise ValueError("Duplicate metadata key " + ident)
            result[ident] = {col: clean(row[col]) for col in fields}
    if not result:
        raise ValueError("No metadata rows")
    return result

def audit(counts, metadata, key='sample_id', reference=None, fields=('condition','batch')):
    if not fields or key in fields or len(set(fields))!=len(fields):
        raise ValueError('Fields must be distinct and exclude the key')
    ids = header(counts)
    md = sheet(metadata, key, fields)
    ref = sheet(reference, key, fields) if reference is not None else None
    sets = {'metadata':md}
    if ref is not None:
        sets['reference'] = ref
    diffs = {name:dict(missing=sorted(set(ids)-set(rows)), extra=sorted(set(rows)-set(ids)))
             for name,rows in sets.items()}
    mismatch = any(d['missing'] or d['extra'] for d in diffs.values())
    idx = {k:i for i,k in enumerate(md,1)}
    order = [idx[k] for k in ids] if set(ids)==set(md) else []
    conflicts = []
    if ref is not None:
        for k in ids:
            if k in ref and k in md:
                for col in fields:
                    if ref[k][col] != md[k][col]:
                        conflicts.append(dict(sample_id=k,field=col))
    status = ('different_sets' if mismatch else 'disputed_fields' if conflicts else
              'reorder_by_id' if list(md)!=ids else 'aligned')
    return dict(status=status,observations=len(ids),metadata_rows=len(md),
                compared_fields=list(fields),key_differences=diffs,
                metadata_rows_in_count_order_1based=order,disputed_fields=conflicts,
                reference_check='provided' if ref is not None else 'absent',
                scope='Header and declared fields only. Contents and biological identity unverified.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('counts')
    p.add_argument('metadata')
    p.add_argument('--key', default='sample_id')
    p.add_argument('--reference')
    p.add_argument('--fields',nargs='+',default=['condition','batch'])
    a=p.parse_args()
    try:
        z=audit(a.counts,a.metadata,a.key,a.reference,a.fields)
    except (ValueError, OSError, EOFError, csv.Error) as e:
        print(json.dumps(dict(status="invalid",detail=str(e))))
        sys.exit(2)
    print(json.dumps(z,indent=2))
    sys.exit(dict(aligned=0,reorder_by_id=1,different_sets=2,disputed_fields=2)[z['status']])
