"""Order a TSV by exact count IDs, retaining every metadata column. Python 3.10+.

Input count TSV must start with exactly one feature ID column. Reads its header only.
Never overwrites a file or guesses an ID mapping. Agreement is a file-level check.
"""
import argparse
import csv
import os
from pathlib import Path
import sys
import unicodedata

def field(x):
    if not x or x != x.strip() or any(unicodedata.category(ch) in ('Cc','Cf') for ch in x):
        raise ValueError('Blank, padded or invisible character in a key or required field')
    return x

def valid(seq):
    if not seq or len(seq)!=len(set(seq)):
        raise ValueError('Empty or duplicate headers')
    return [field(v) for v in seq]

def read_sheet(path,key,fields):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        rows=csv.reader(f,delimiter='\t',strict=True)
        names=valid(next(rows,[]))
        if not {key,*fields}<=set(names):
            raise ValueError("A required column is missing")
        idx=names.index(key)
        values={}
        for r in rows:
            if len(r)!=len(names): raise ValueError('Check field counts or blank lines')
            k=field(r[idx])
            if k in values: raise ValueError('Duplicate sample ID')
            for col in fields: field(r[names.index(col)])
            values[k]=r
    return names,values

def align(counts,metadata,target,reference=None,key='sample_id',fields=('condition','batch')):
    if target.suffix.lower()!='.tsv':
        raise ValueError("Use a new .tsv output path")
    if key in fields or len(set(fields))!=len(fields) or not fields:
        raise ValueError("Specify distinct fields, excluding the key")
    with counts.open('r',encoding='utf-8-sig',newline='') as f:
        head=next(csv.reader(f,delimiter='\t',strict=True),[])
        if not head or head[0] in head[1:]:raise ValueError("Check count header")
        ids=valid(head[1:])
    names,values=read_sheet(metadata,key,fields)
    if set(ids)!=set(values): raise ValueError("Count and metadata ID sets differ")
    if reference is not None:
        cols,truth=read_sheet(reference,key,fields)
        if set(ids)!=set(truth): raise ValueError("Reference ID set differs")
        for k in ids:
            for q in fields:
                if values[k][names.index(q)]!=truth[k][cols.index(q)]:
                    raise ValueError("Disputed field. Reconcile the original record first")
    # Preserve the original row values. Write a new UTF-8/LF TSV with exclusive creation.
    fd=os.open(target,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
    try:
        with os.fdopen(fd,'w',encoding='utf-8',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(names)
            w.writerows(values[k] for k in ids)
        n2,v2=read_sheet(target,key,fields)
        if n2!=names or v2!=values or list(v2)!=ids:raise ValueError('Output round trip failed')
    except Exception:
        target.unlink(missing_ok=True)
        raise
    return len(ids)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('counts','metadata','output'): p.add_argument(arg,type=Path)
    p.add_argument('--reference',type=Path)
    p.add_argument('--key',default='sample_id')
    p.add_argument('--fields',nargs='+',default=['condition','batch'])
    a=p.parse_args()
    try:
        n=align(a.counts,a.metadata,a.output,a.reference,a.key,a.fields)
    except (OSError,ValueError,csv.Error) as e:
        print('STOP:',str(e),file=sys.stderr)
        sys.exit(2)
    print(n,'rows aligned. Reference fields checked.' if a.reference else
          'rows aligned. No external reference supplied. Assignments unverified.')
