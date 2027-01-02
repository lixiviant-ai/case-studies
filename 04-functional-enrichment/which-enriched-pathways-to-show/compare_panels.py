"""Compare two choose_labels.py gene columns from the same eligible hit sets."""
from pathlib import Path
import argparse
import csv


def column(file, key):
    values = {}
    with file.open(encoding="utf-8-sig",newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or not {"gene",key} <= set(reader.fieldnames):
            raise ValueError("missing gene or chosen coverage field")
        for row in reader:
            g = row["gene"]
            if not g or g in values or row[key] not in {"0","1"}:
                raise ValueError("empty or duplicate gene, or invalid coverage indicator")
            values[g] = int(row[key])
    if not values:
        raise ValueError("empty ledger")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("--base",choices=["ranked","greedy"],default="ranked")
    parser.add_argument("--candidate",choices=["ranked","greedy"],default="greedy")
    parser.add_argument("--out",required=True,type=Path)
    args = parser.parse_args()
    a,b = column(args.reference,args.base),column(args.trial,args.candidate)
    if a.keys()!=b.keys():
        raise ValueError("gene universes differ, check eligibility and identifiers")
    x,y = {g for g in a if a[g]}, {g for g in b if b[g]}
    with args.out.open("x",encoding="utf-8",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["symbol","reference","trial","change"])
        for g in sorted(a):
            change = {(1,0):"lost",(0,1):"gained",(1,1):"retained",(0,0):"neither"}[a[g],b[g]]
            w.writerow([g,a[g],b[g],change])
    print(f"{len(x)} to {len(y)} of {len(a)}. {len(y-x)} gained, {len(x-y)} lost, {len(a)-len(y)} omitted.")


if __name__ == "__main__":
    main()
