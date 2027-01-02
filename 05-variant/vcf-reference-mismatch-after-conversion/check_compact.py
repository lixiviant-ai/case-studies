"""Offline reproduction from the three-base SNV windows. No external tools."""
from pathlib import Path
from collections import Counter
import hashlib,csv,math
here=Path(__file__).resolve().parent

def require(ok,what):
    if not ok:
        raise ValueError(what)

def compact():
    path=here/"input/snv_windows.csv"
    require(hashlib.sha256(path.read_bytes()).hexdigest()=="1aeaeb53e4fcc55ad4a6e11511b8ba81529183110b74158c08267543683fbdc5","windows hash")
    with path.open() as f:
        rows=[(int(i),int(p),a,l,c,r) for i,p,a,l,c,r in list(csv.reader(f))[1:]]
    require(len(rows)==len(set(r[0] for r in rows))==len(set(r[1] for r in rows))==186,"row identity")
    ledger=[]
    totals=[]
    for d in (0,-1,1):
        passes=0
        for i,p,a,l,c,r in rows:
            require(c==a and {l,c,r}<=set("ACGT"),"base or anchor")
            seen=(l,c,r)[1+d]
            passes+=int(a==seen)
            ledger.append([str(x) for x in (d,i,p,p+d,a,seen,int(a==seen))])
        totals.append([str(x) for x in (d,len(rows),passes,len(rows)-passes,passes if d else 0)])
    for file,expected in (("position_ledger",ledger),("reference",totals)):
        with (here/"expected"/(file+".csv")).open() as f:
            require(list(csv.reader(f))[1:]==expected,file+" disagrees with recomputation")
    sets=[[p+d for d,t in zip((-1,0,1),(l,c,r)) if t==a] for i,p,a,l,c,r in rows]
    require(all(max(x)<min(y) for x,y in zip(sets,sets[1:])),"possible coordinates overlap or cross")
    categories=Counter((l==a,r==a) for i,p,a,l,c,r in rows)
    require([categories[x] for x in [(True,False),(False,True),(True,True),(False,False)]]==[34,36,7,109],"neighbour counts")
    count=math.prod(len(s) for s in sets)
    require(count == 2**70 * 3**7,"coordinate count")
    print("Verified 558 placements across 186 SNVs. Literal matches at 0, -1, +1:",*[t[2] for t in totals])
    print("Left only 34 | Right only 36 | Both neighbours 7 | Neither 109")
    print("Strictly ordered REF-compatible position vectors within ±1, including the original:",count)
    return rows

if __name__=="__main__":
    compact()
