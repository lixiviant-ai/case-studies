"""Synthetic paired study. Standard library only. No service calls or uploads."""
import csv
import io
import math
import hashlib
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"
A = (2,)*6 + (-1,)*2
B = (2,)*5 + (-1,)*3
D = tuple(f"S{i}" for i in range(1,9))
S = tuple(product((1,-1),repeat=8))
LABELS = ("overlap","apart")
DIGEST = "cd03fbc0f17524597ef9155d938fc2ea133317dde2c351bdbc98ddc2e5a6bd01"

def check(condition, message):
    if not condition:
        raise ValueError(message)

def emit(target, data, write):
    b=data.encode('utf-8')
    if write:
        target.write_bytes(b)
    else:
        check(target.read_bytes()==b, f"Mismatch in {target.name}")

def table(rows,sep=','):
    b=io.StringIO()
    csv.writer(b, delimiter=sep,lineterminator='\n').writerows(rows)
    return b.getvalue()

def dot(v,s):
    return sum(x*y for x,y in zip(v,s,strict=True))

def tail(x):
    return sum(abs(dot(x,s))>=abs(sum(x)) for s in S)

def totals(a,b,x=1,y=1):
    return tuple(x*i+y*j for i,j in zip(a,b,strict=True))

def placements():
    check((tail(A),tail(B))==(20,56),"individual counts")
    lines=[("negative_B_pairs","joint_negatives","tail","normalized_tail","assignments","two_sided_p")]
    for ix in combinations(range(8),3):
        b=tuple(-1 if i in ix else 2 for i in range(8))
        h=len(set(ix)&{6,7})
        a=totals(A,b)
        w=totals(A,b,13,14)
        n=tail(a)
        check((sum(a),tail(b),tail(w),n)==(17,56,n,(2,16,24)[h]), "placements")
        check(tail(a[::-1])==tail(tuple(-v for v in a))==n,"invariance")
        lines.append((" ".join(str(j+1) for j in ix),h,n,n,256,n/256))
    check(Counter(r[1] for r in lines[1:])=={0:20,1:30,2:6},"counts")
    return lines

def original(label):
    b=B if label=="overlap" else B[::-1]
    rows={f"{k}{j}":tuple(j*x for x in v) for k,v in (("A",A),("B",b)) for j in range(10,18)}
    check(tuple(map(sum,zip(*rows.values())))==tuple(108*i for i in totals(A,b)), "scaled target")
    # Original background is constant within row. We only use sums here.
    rows.update({f"Z{i:02d}":(3*i-139+1/16,)*8 for i in range(84)})
    return rows

def sets(distinct):
    if distinct:
        return {"TARGET":[f"G{i:02d}" for i in range(16)],
                "REFERENCE":[f"G{i:02d}" for i in range(16,96,4)]}
    return {"TARGET":[f"{k}{j}" for k in "AB" for j in range(10,18)],
            "REFERENCE":[f"Z{i:02d}" for i in range(0,80,4)]}

def load_matrix(p):
    with p.open(encoding="utf-8",newline="") as f:
        h,*rows=csv.reader(f,delimiter='\t')
    check(h==['gene',*D] and len(rows)==100 and all(len(r)==9 for r in rows),"dimensions")
    return {k:tuple(map(int,r)) for k,*r in rows}

def round_t(v,s,places):
    # t^2 = 7*sum(s*x)^2/(8*sum(x^2)-sum(s*x)^2). Nearest integer, half even.
    z=dot(v,s)
    den=8*dot(v,v)-z*z
    check(den>0,"constant row")
    num=7*z*z*10**(2*places)
    u=math.isqrt(num//den)
    delta=4*num-den*(2*u+1)**2
    u+=int(delta>0 or (delta==0 and u%2==1))
    return -u if z<0 else u

def scoremap(rows,s,places=9):
    return {k:round_t(v,s,places) for k,v in rows.items()}

def score_es(scores, target):
    """Signed largest excursion for weight one. All steps use integers. Choose positive on exact peak ties."""
    hit=set(target)
    order=sorted(scores,key=scores.get,reverse=True)
    check(len(set(scores.values()))==len(order)==100,"tied scores or missing rows")
    check(hit.issubset(scores) and len(hit)==16,"membership")
    miss=len(order)-len(hit)
    mass=sum(abs(scores[k]) for k in hit)
    check(mass>0,"zero hit mass")
    current=top=bottom=0
    for k in order:
        current+=miss*abs(scores[k]) if k in hit else -mass
        top=max(top,current)
        bottom=min(bottom,current)
    check(current==0,"endpoint")
    return F(top if top>=-bottom else bottom,miss*mass)

def decimal_string(x,n):
    whole,frac=divmod(abs(x),10**n)
    return ('-' if x<0 else '')+f"{whole}.{frac:0{n}d}"

def rankfile(scores,fmt):
    return table(((k,fmt(scores[k])) for k in sorted(scores,key=scores.get,reverse=True)),'\t')

def evaluate(write=False):
    emit(OUT/'placements.csv',table(placements()),write)
    orig=[original(k) for k in LABELS]
    for label,m in zip(LABELS,orig):
        emit(DATA/f'original_{label}.tsv',table([['gene',*D],*[[k,*v] for k,v in m.items()]],'\t'),write)
        sums={k:sum(v) for k,v in m.items()}
        rnk=rankfile(sums,lambda x:str(float(x)))
        check(hashlib.sha256(rnk.encode()).hexdigest()==DIGEST,'original RNK digest')
        emit(DATA/'original.rnk',rnk,False)
        check(score_es({k:int(v*2) for k,v in sums.items()},sets(False)["TARGET"])==F(25,42),"original ES")
    for idx,name in enumerate(["original","distinct"]):
        emit(DATA/(name+".gmt"),table(([k,"synthetic",*v] for k,v in sets(idx).items()),'\t'),write)

    m1,m2=[load_matrix(DATA/f'distinct_{k}.tsv') for k in LABELS]
    check(list(m1)==list(m2)==[f"G{i:02d}" for i in range(100)],"IDs out of order")
    target=sets(True)["TARGET"]
    for j,k in enumerate(m1):
        check(m2[k]==(m1[k][::-1] if 8<=j<16 else m1[k]),"between-matrix change")
        check(sorted(m1[k])==sorted(m2[k]) and tail(m1[k])==tail(m2[k]),"per-gene invariance")
    scorefiles=[]
    runs=[]
    for label,m,b in zip(LABELS,[m1,m2],[B,B[::-1]]):
        sums=list(map(sum,zip(*(m[k] for k in target))))
        check(sums==[8000*i for i in totals(A,b)],"group sums")
        check(tail(sums)==(24 if label=='overlap' else 2),"distinct sum")
        for k,u in combinations(target,2):
            x,y=m[k],m[u]
            check(any(i*y[0]!=j*x[0] for i,j in zip(x,y)), "proportional target rows")
        for n in (6,9,12):
            es=[score_es(scoremap(m,s,n),target) for s in S]
            check(all(abs(es[i])==abs(es[-1-i]) for i in range(256)), "complement signs")
            vals=list(map(abs,es))
            t=sum(x>=vals[0] for x in vals)
            check(vals[0]==F(13,14) and t==(14 if label=='overlap' else 12),"ES tails")
            if n==9:
                runs.append(es)
                scorefiles.append(rankfile(scoremap(m,S[0]),lambda x:decimal_string(x,n)))
                print(label,"observed ES",es[0],"greater",sum(x>vals[0] for x in vals),
                      "equal",vals.count(vals[0]),"inclusive",t,"of 256")
    check(scorefiles[0]==scorefiles[1],"different t rankings")
    emit(DATA/'distinct.rnk',scorefiles[0],write)
    by_sign=[["signs_S1_to_S8","overlap_ES_fraction","apart_ES_fraction","overlap_tail","apart_tail"]]
    for s,x,y in zip(S,*runs):
        by_sign.append([''.join('+' if z>0 else '-' for z in s),str(x),str(y),int(abs(x)>=F(13,14)),int(abs(y)>=F(13,14))])
    emit(OUT/'es_by_sign.csv',table(by_sign),write)
    print('Tail intersections (overlap, apart)',dict(Counter(tuple(x[-2:]) for x in by_sign[1:])))
    print('PASS. 56 placements, two shared RNKs, 256 sign patterns per panel, 6/9/12 decimals.')

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--write',action='store_true',help='regenerate derived files in this copy')
    evaluate(p.parse_args().write)
