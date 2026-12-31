"""Integrity of supplied files and optional comparison with fresh output."""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import math
ROOT=Path(__file__).resolve().parent
def need(ok,why):
    if not ok:
        raise ValueError(why)
def check_artifacts():
    records=(ROOT/"SHA256SUMS.txt").read_text(encoding="utf8").splitlines()
    for row in records:
        digest,name=row.split("  ",1)
        target=(ROOT/name).resolve()
        need(ROOT in target.parents and target.is_file(),name)
        need(sha256(target.read_bytes()).hexdigest()==digest,"file has changed: "+name)
    print("PASS. Checked",len(records),"distributed file digests.")
def equal(a,b):
    if a==b:
        return True
    try:
        return math.isclose(float(a),float(b),rel_tol=0,abs_tol=1.1e-10)
    except ValueError:
        return False
def compare():
    originals=sorted((ROOT/"results").glob("*.csv"))
    need(len(originals)==13,"expected 13 result tables")
    for path in originals:
        with path.open(encoding="utf8",newline="") as a, (ROOT/"replayed"/path.name).open(encoding="utf8",newline="") as b:
            for n,(x,y) in enumerate(zip(csv.reader(a),csv.reader(b),strict=True),1):
                need(len(x)==len(y) and all(equal(i,j) for i,j in zip(x,y)),f"{path.name} line {n}")
    print("PASS. Replayed all",len(originals),"result tables.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare",action="store_true")
    opts=p.parse_args()
    check_artifacts()
    if opts.compare:
        compare()
