"""Compare two one-to-one same-assembly SNV exports by source key. No network or auto-repair."""
import argparse
import csv
from pathlib import Path
import re
import sys
from collections import Counter

HEADER = ["key","contig","pos1","ref","alt"]

def read_table(path):
    table = {}
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(rows, None) != HEADER:
            raise ValueError("expected five tab-separated columns: " + ", ".join(HEADER))
        for i, r in enumerate(rows, 2):
            if len(r)!=5:
                raise ValueError(f"line {i}: wrong field count")
            k,c,p,a,b = r
            if any(not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.:-]*", v) for v in (k,c)):
                raise ValueError(f"line {i}: need unpadded simple keys and contig names")
            if k in table:
                raise ValueError(f"line {i}: repeated key")
            if not re.fullmatch("[1-9][0-9]*", p):
                raise ValueError(f"line {i}: require a positive one-based integer")
            if {a,b} - set("ACGT") or a==b:
                raise ValueError(f"line {i}: require one biallelic uppercase A/C/G/T SNV")
            table[k] = (c,p,a,b)
    return table

def compare(before, after):
    if not before:
        raise ValueError("empty original table")
    for k in sorted(before.keys() | after.keys()):
        x,y = before.get(k),after.get(k)
        delta = ""
        if x is None:
            flag = "unexpected"
        elif y is None:
            flag = "missing"
        else:
            flag = "+".join(h for h,u,v in zip(HEADER[1:],x,y) if u!=v) or "unchanged"
            if x[0]==y[0]:
                delta = str(int(y[1])-int(x[1]))
        yield (k,flag,delta,*(x or ("",)*4),*(y or ("",)*4))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("before","after","report"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    try:
        report=list(compare(read_table(a.before),read_table(a.after)))
        with a.report.open("x",encoding="utf-8",newline="") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(["key","difference","pos1_delta"]+[f"{s}_{field}" for s in ("before","after") for field in HEADER[1:]])
            w.writerows(report)
        counts=Counter(r[1] for r in report)
        print("  ".join(f"{k}={v}" for k,v in sorted(counts.items())))
        return int(set(counts)!={"unchanged"})
    except (OSError,ValueError,csv.Error) as e:
        print(f"Cannot compare: {e}",file=sys.stderr)
        return 2
if __name__=="__main__":
    sys.exit(main())
