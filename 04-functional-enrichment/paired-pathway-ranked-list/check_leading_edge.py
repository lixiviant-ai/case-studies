"""Standalone check for the paired-pathway article. Python 3.10+.

By default reads the eight synthetic data files in ./data. No other companion
code, stored answers, web services or optional dependencies are needed.
--packages adds high-level GSEApy and SciPy checks with the pinned versions.
--data points to a different candidate companion's data folder.
"""
from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from statistics import correlation

SIGNS = tuple(product((1, -1), repeat=8))
BASE = SIGNS[0]
S8 = (1,)*7 + (-1,)
S1 = (-1,) + (1,)*7
CASES = ("overlap", "apart")
HERE = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def toy():
    a = (2,)*6 + (-1,)*2
    counts = Counter()
    for neg in combinations(range(8), 3):
        b = tuple(-1 if i in neg else 2 for i in range(8))
        h = len(set(neg) & {6, 7})
        c = [x+y for x,y in zip(a,b)]
        totals = [sum(s*v for s,v in zip(signs,c)) for signs in SIGNS]
        k = sum(abs(z) >= 17 for z in totals)
        v = sum(z*z for z in totals) // 256
        r = correlation(a,b)
        check(sum(c)==17 and v==sum(z*z for z in c)==53+18*h, "sum or sign variance")
        check(k==(2,16,24)[h], "sum tail")
        check(abs(r - (8*h-6)/(180**0.5))<1e-12, "correlation")
        counts[h,round(r,6),v,k]+=1
    check(len(counts)==3 and sorted(counts.values())==[6,20,30], "placements")
    for (h,r,v,k),n in sorted(counts.items(),reverse=True):
        print(f"Shared {h}: {n:2} placements, r={r:+.6f}, sign variance={v}, sum tail={k}/256")


def read_panel(root, name):
    matrices = []
    for key in CASES:
        header,*rows = (root/f"{name}_{key}.tsv").read_text(encoding="utf-8").splitlines()
        check(header.split()==["gene"]+[f"S{i}" for i in range(1,9)], "donor keys or order")
        conv = int if name=="distinct" else D
        m = {g:tuple(map(conv,vals)) for g,*vals in map(str.split,rows)}
        check(len(rows)==len(m)==100 and all(len(v)==8 for v in m.values()), "matrix shape")
        matrices.append(m)
    a,b = matrices
    check(a.keys()==b.keys() and all(sorted(a[g])==sorted(b[g]) for g in a), "row multisets")
    sets = {s:set(ids) for s,desc,*ids in map(str.split,(root/f"{name}.gmt").read_text().splitlines())}
    target = sets["TARGET"]
    check(len(target)==16 and target<=a.keys(), "target")
    return matrices, target


def paired_t(x,signs):
    # Use a high-precision centered sample variance, independently of exact.py.
    with localcontext() as ctx:
        ctx.prec=60
        d=[D(v*s) for v,s in zip(x,signs)]
        mean=sum(d)/8
        se2=sum((z-mean)**2 for z in d)/56
        check(se2>0,"constant t input")
        return (mean/se2.sqrt()).quantize(D("0.000000001"), rounding=ROUND_HALF_EVEN)


def walk(scores, target):
    order=sorted(scores,key=scores.get,reverse=True)
    check(len(set(scores.values()))==len(order), "tied scores")
    mass=sum(abs(F(scores[g])) for g in target)
    curve=[]
    z=F()
    for g in order:
        z+=abs(F(scores[g]))/mass if g in target else -F(1,len(order)-len(target))
        curve.append(z)
    check(z==0, "nonzero endpoint")
    peak=max(curve,key=lambda w:(abs(w),w))
    pos=curve.index(peak)+1
    # The article's observed, S8 and S1 examples all have positive peaks.
    edge=tuple(g for g in order[:pos] if g in target) if peak>0 else ()
    return peak,pos,edge,curve


def rnk(scores):
    return "".join(f"{k}\t{scores[k]}\n" for k in sorted(scores,key=scores.get,reverse=True))


def run(root):
    toy()
    for name in ("original","distinct"):
        matrices,target=read_panel(root,name)
        exp,rank=(F(25,42),50) if name=="original" else (F(13,14),22)
        obs=[]
        for m in matrices:
            scores = {g:sum(row).quantize(D("0.1")) if name=="original" else paired_t(row,BASE)
                      for g,row in m.items()}
            if name=="original":
                check(all(scores[g]==sum(row) for g,row in m.items()),"original precision")
            check(rnk(scores).encode()==(root/f"{name}.rnk").read_bytes(),f"{name} RNK bytes")
            obs.append(walk(scores,target))
        check(obs[0]==obs[1] and obs[0][:2]==(exp,rank) and len(obs[0][2])==16,"observed walk")
        print(f"{name}: RNK bytes match. All 100 running sums and the ordered leading edge match. ES={exp}, rank={rank}, 16/16.")
    tables=[]
    for key,m in zip(CASES,matrices):
        table={}
        for signs in SIGNS:
            scores={g:paired_t(x,signs) for g,x in m.items()}
            es,pos,edge,_=walk(scores,target)
            table[signs]=(es,pos,edge)
        for signs,label in [(S8,"S8"),(S1,"S1")]:
            es,pos,edge=table[signs]
            check(es>0,"positive example")
            print(f"{key} {label}: ES={float(es):.6f}, rank={pos}, {len(edge)}/16, {','.join(edge)}")
        check(all(abs(table[s][0])==abs(table[tuple(-v for v in s)][0]) for s in SIGNS), "complements")
        tables.append(table)
    a,b=tables
    check(a[S8][:2]==(F(20,21),20) and set(a[S8][2])==target,"S8 overlap")
    check(b[S8][:2]==(F(35931364547,42533922473),10) and
          set(b[S8][2])=={f"G{i:02}" for i in range(8)},"S8 apart")
    check(a[S1][:2]==(F(3,4),37) and b[S1][:2]==(F(20,21),20),"S1")
    high=F(13,14)
    counts=Counter((abs(a[s][0])>=high,abs(b[s][0])>=high) for s in SIGNS)
    check([counts[k] for k in [(True,True),(True,False),(False,True),(False,False)]]==[4,10,8,234],"joint flags")
    for t,n in zip(tables,(12,10)):
        check(sum(abs(v[0])>high for v in t.values())==n and sum(abs(v[0])==high for v in t.values())==2,"tails")
    print("Absolute ES tails 14/256 and 12/256. Both 4, overlap only 10, apart only 8, neither 234.")
    return tables


def package_check(root,tables):
    from importlib.metadata import version
    import numpy as np
    import pandas as pd
    import scipy.stats as stats
    import gseapy as gp
    for package,pin in (("gseapy","1.3.2"),("numpy","2.3.5"),("scipy","1.17.0"),("pandas","2.2.3")):
        check(version(package)==pin, f"use {package} {pin}")
    fixed=dict(permutation_num=10000,seed=731,threads=1,weight=1,method="permutation",min_size=15,max_size=500)
    def result(scores, name, opts):
        out=gp.prerank(rnk=scores,gene_sets=str(root/f"{name}.gmt"),outdir=None,no_plot=True,**opts)
        return out.res2d.set_index("Term").loc["TARGET"]
    for name,expected in (("original",(1.883126,1.868028)),("distinct",(2.390620,2.404541))):
        for opts,ref in zip((fixed,{}),expected):
            r=result(str(root/f"{name}.rnk"),name,opts)
            check(abs(float(r["NES"])-ref)<0.0000005,"NES")
            check(abs(float(r["ES"])-(25/42 if name=="original" else 13/14))<1e-12,"ES")
            print(f'{name} {("fixed" if opts else "defaults")}: NES={float(r["NES"]):.6f}, printed nominal p={r["NOM p-val"]}')
    for key,t in zip(CASES,tables):
        frame=pd.read_table(root/f"distinct_{key}.tsv",index_col=0)
        for signs in (BASE,S8,S1):
            es,pos,edge=t[signs]
            x=frame.to_numpy()*np.array(signs)
            z=stats.ttest_1samp(x,0,axis=1).statistic.round(9)
            r=result(pd.Series(z,index=frame.index,name="t"),"distinct",fixed)
            check(abs(float(r["ES"])-float(es))<1e-12, "GSEApy ES")
            check(r["Tag %"]==f"{len(edge)}/16" and float(r["Gene %"].rstrip("%"))==pos, "peak counts")
            check(r["Lead_genes"].split(";")==list(edge),"leading edge IDs/order")
    print("GSEApy 1.3.2 matches all six positive peaks, positions, tag counts and ordered leading edges.")


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=HERE/"data")
    ap.add_argument("--packages",action="store_true")
    args=ap.parse_args()
    tables=run(args.data)
    if args.packages:
        package_check(args.data,tables)
    print("PASS")
