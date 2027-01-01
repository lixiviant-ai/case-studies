#!/usr/bin/env python3
"""Exact, offline calculations for the synthetic paired sign-flip study.
Run without options to compare every shipped CSV to a fresh calculation.
Use --write to rebuild. For a design-only screen use --pairs N --proteins M.
"""
from argparse import ArgumentParser
from csv import DictWriter
from fractions import Fraction as F
from io import StringIO
from itertools import product
from math import ceil, comb
from pathlib import Path
from collections import Counter

HERE = Path(__file__).resolve().parent
ALPHA = F(1, 20)
VOTES = (1, 2, 3, 4, 5, 6, 7, -20)
ZERO_SUM = (1, 1, 1, 1, 1, 1, -6)
SLOTS = (1, 1, 1, -1, -1, -1)  # left minus right under the sharp null
OBS = SLOTS                       # +1 assigns B to the left
SIX = list(product([1, -1], repeat=6))
# Synthetic frozen log2-intensity differences expressed in eighths.
EIGHTHS = {
    "P01": (2, 3, 1, 4, 2, 5),
    "P02": (-2, -4, -3, -1, -2, -3),
    "P03": (4, 2, 3, 3, 5, 2),
    "P04": (-1, -2, -1, -4, -2, -3),
    "P05": (2, 2, 2, 2, 2, -1),
    "P06": (3, -1, -2, 1, -4, 3),
}
A_ROWS = (
    (21,22,23,22,21,23), (24,23,23,22,25,23), (19,20,18,21,19,20),
    (17,18,20,21,19,20), (23,25,22,23,21,24), (17,17,18,19,18,16)
)

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def signed(x, y):
    return tuple(a*b for a,b in zip(x,y,strict=True))

def tail(d):
    """Inclusive, two-sided absolute sum, full uniform independent sign law."""
    obs = abs(sum(d))
    return sum(abs(sum(signed(d,s)))>=obs for s in product([1,-1],repeat=len(d)))

def adjusted(ps, by):
    m = len(ps)
    h = sum((F(1,i) for i in range(1,m+1)), F(0)) if by else F(1)
    order = sorted(range(m), key=ps.__getitem__)
    out = [None]*m
    best = F(1)
    for r in range(m,0,-1):
        j = order[r-1]
        best = min(best, ps[j]*h*m/r)
        out[j] = best
    cutoff = max([r for r,j in enumerate(order,1) if ps[j]<=ALPHA*r/(h*m)] or [0])
    require({j for j,q in enumerate(out) if q<=ALPHA}==set(order[:cutoff]), "step-up mismatch")
    return out

def screen(n,m):
    require(1<=n<=1000 and 1<=m<=10000,"Provide 1..1000 pairs and 1..10000 proteins.")
    h = sum((F(1,i) for i in range(1,m+1)), F(0))
    floor = F(2,2**n)
    first = next(k for k in range(1,1001) if F(2,2**k)<=ALPHA/h)
    return {"pairs":n, "proteins":m, "two_sided_floor":str(floor),
            "BH_first_possible_rank":ceil(m*floor/ALPHA) if floor<=ALPHA else "none",
            "BY_largest_cutoff":f"{float(ALPHA/h):.10f}",
            "BY_first_possible_rank":ceil(m*h*floor/ALPHA) if floor<=ALPHA/h else "none",
            "BY_minimum_pairs_for_any_possible_call":first}

def assignment_tables():
    rows, totals = [], []
    for label, support, gaps, obs in [
        ("independent", SIX, SLOTS, OBS),
        ("balanced", [z for z in SIX if sum(z)==0], SLOTS, OBS),
        ("shared", [(1,)*6,(-1,)*6], (1,)*6, (1,)*6)
    ]:
        sums = [sum(signed(z,gaps)) for z in support]
        count = Counter(sums)
        matched = {"independent":[1,6,15,20,15,6,1],
                   "balanced":[1,0,9,0,9,0,1], "shared":[1,0,0,0,0,0,1]}[label]
        require([count[v] for v in range(-6,7,2)]==matched, label+" histogram")
        for z,score in zip(support,sums,strict=True):
            correct = F(sum(abs(s)>=abs(score) for s in sums),len(sums))
            naive = F(tail(signed(z,gaps)),64)
            rows.append(dict(design=label, treatment_positions="".join("L" if e==1 else "R" for e in z),
                             observed=int(z==obs), signed_sum=score, abs_sum=abs(score),
                             weight=str(F(1,len(sums))), extreme_for_observed=int(abs(score)>=6),
                             design_p=str(correct), full_flips_p=str(naive),
                             design_reject=int(correct<=ALPHA), full_flips_reject=int(naive<=ALPHA)))
        block = [r for r in rows if r["design"]==label]
        require(sum(r["observed"] for r in block)==1 and sum(signed(obs,gaps))==6,"observation")
        ext = sum(r["extreme_for_observed"] for r in block)
        totals.append(dict(design=label, assignments=len(sums), tails=ext, observed_p=str(F(ext,len(sums))),
                           size_design=str(F(sum(r["design_reject"] for r in block),len(sums))),
                           size_if_full_flips=str(F(sum(r["full_flips_reject"] for r in block),len(sums)))))
    require([(r["observed_p"],r["size_design"],r["size_if_full_flips"]) for r in totals]==
            [("1/32","1/32","1/32"),("1/10","0","1/10"),("1","0","1")],"design rates")
    return rows, totals

def skew_tables():
    by_k, raw = {}, []
    for sample in product((1,-9),repeat=6):
        k = sample.count(-9)
        mass = F(9,10)**(6-k)*F(1,10)**k
        p = F(tail(sample),64)
        require((p<=ALPHA)==(k in (0,6)), "wrong rejection region")
        require(p==by_k.setdefault(k,p),"order dependence")
        raw.append(dict(sample=" ".join(map(str,sample)),negatives=k,probability=str(mass),
                        full_flips_p=str(p),reject=int(p<=ALPHA)))
    require(sum(F(r["probability"]) for r in raw)==1,"sample weights")
    reject = sum(F(r["probability"])*r["reject"] for r in raw)
    require(reject==F(9,10)**6+F(1,10)**6==F(531442,1000000),"skew rate")
    grouped=[]
    for k in range(7):
        same = [r for r in raw if r["negatives"]==k]
        prob = sum(F(r["probability"]) for r in same)
        require(len(same)==comb(6,k) and prob==F(comb(6,k)*9**(6-k),10**6),"binomial weights")
        grouped.append(dict(negative=k,patterns=len(same),sample_probability_total=str(prob),
                            naive_signflip_p=str(by_k[k]),reject_at_5pct=by_k[k]<=ALPHA))
    return raw,grouped

def methods():
    rank = tuple(sorted(map(abs,VOTES)).index(abs(v))+1 for v in VOTES)
    hits = [tail(tuple(1 if x>0 else -1 for x in VOTES)),
            tail(tuple(r if v>0 else -r for r,v in zip(rank,VOTES,strict=True))),tail(VOTES)]
    require(hits==[18,50,220],"three statistics")
    return [dict(statistic=name,tail_count=c,patterns=256,p=str(F(c,256)),decimal=float(F(c,256)))
            for name,c in zip(["sign_count","signed_rank","linear_sum"],hits,strict=True)]

def panel():
    rows, d = [], {}
    for (pid,counts),a in zip(EIGHTHS.items(),A_ROWS,strict=True):
        d[pid]=tuple(F(x,8) for x in counts)
        for j,(u,e) in enumerate(zip(a,d[pid],strict=True),1):
            rows.append(dict(protein=pid,pair=f"D{j}",A_log2=u,B_log2=float(u+e),B_minus_A=float(e)))
    results=[]
    for variant in ["base","one_sign_changed"]:
        cases = d.copy()
        if variant=="one_sign_changed":
            cases["P04"]=(-d["P04"][0],)+d["P04"][1:]
        ps=[F(tail(v),64) for v in cases.values()]
        bh,by = adjusted(ps,False),adjusted(ps,True)
        if variant=="base":
            require(ps==[F(1,32)]*4+[F(1,16),F(1)],"raw panel")
            require(bh==[F(3,64)]*4+[F(3,40),F(1)],"BH panel")
            require(by==[F(147,1280)]*4+[F(147,800),F(1)],"BY panel")
        else:
            require(ps[3]==F(3,32) and min(bh)==F(1,16),"single sign case")
        for i,(pid,v) in enumerate(cases.items()):
            results.append(dict(panel=variant,protein=pid,sum_B_minus_A=str(sum(v)),
                 tail_count=int(ps[i]*64),assignments=64,p=str(ps[i]),BH=str(bh[i]),BY=str(by[i]),
                 BH_call=int(bh[i]<=ALPHA),BY_call=int(by[i]<=ALPHA)))
    return rows,results

def tables():
    # Zeros duplicate assignments, ties are counted, the two-sided test is sign-invariant.
    require(tail([1]*5+[0])==4 and tail([0]*6)==64,"zero rule")
    require(tail([1]*6)==tail([-1]*6)==2 and tail([6])==2,"direction")
    require(tail(VOTES)==tail(tuple(-x for x in VOTES)),"two-sided reversal")
    for n in range(1,7):
        for nz in range(n+1):
            require(F(tail([1]*nz+[0]*(n-nz)),2**n)==min(1,F(2,2**nz)),"zero floor")
    # The next possible nonzero two-sided count after 2 is at least 4.
    for m in range(1,21):
        for k in range(m+1):
            ps=[F(1,32)]*k+[F(1,16)]*(m-k)
            bh = sum(x<=ALPHA for x in adjusted(ps,False))
            by = sum(x<=ALPHA for x in adjusted(ps,True))
            require(bh==(k if 8*k>=5*m else 0) and (m<3 or by==0),"panel threshold")
    require(tail(ZERO_SUM) == 128 and sum(sum(signed(ZERO_SUM, s)) == 0 for s in product([1, -1], repeat=7)) == 2, "zero-sum regression")
    # 9-pair, 1,000-protein 5% BY crossing regression: 584 -> 0 calls, 585 -> 585 calls.
    require(screen(9, 1000)["BY_first_possible_rank"] == 585, "9-pair BY rank")
    p9_min, p9_next = F(tail((1,) * 9), 512), F(tail((1,) * 8 + (-1,)), 512)
    require((p9_min, p9_next) == (F(2, 512), F(20, 512)), "9-pair tails")
    require(sum(x <= ALPHA for x in adjusted([p9_min] * 584 + [p9_next] * 416, True)) == 0, "584 BY zero")
    require(sum(x <= ALPHA for x in adjusted([p9_min] * 585 + [p9_next] * 415, True)) == 585, "585 BY pass")
    assignments,design=assignment_tables()
    raw,skew=skew_tables()
    data_panel,results=panel()
    screening=[screen(6,m) for m in (1,2,3,6,12,16,100,1000,10000)]
    require([r["BY_minimum_pairs_for_any_possible_call"] for r in screening]==
            [6,6,7,7,7,8,8,9,9],"BY resolution")
    return {"data/paired_panel.csv":data_panel,"tables/assignments.csv":assignments,
            "tables/designs.csv":design,"tables/skew_samples.csv":raw,
            "tables/skew_null.csv":skew,"tables/statistics.csv":methods(),
            "tables/panel.csv":results,"tables/resolution.csv":screening}

def csvbytes(rows):
    f=StringIO(newline="")
    writer=DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return f.getvalue().encode("utf-8")

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    ap.add_argument("--pairs",type=int)
    ap.add_argument("--proteins",type=int)
    a=ap.parse_args()
    if a.pairs is not None or a.proteins is not None:
        if a.write or a.pairs is None or a.proteins is None:
            ap.error("Use --pairs N and --proteins M together, without --write.")
        print("Uniform independent sign flips, two-sided absolute sum, inclusive ties, complete family, 5%.")
        for k,v in screen(a.pairs,a.proteins).items():
            print(k,"=",v)
        print("Only a resolution bound. It cannot establish validity, power or a particular rejection.")
        return
    files=tables()
    for path,rows in files.items():
        p=HERE/path
        b=csvbytes(rows)
        if a.write:
            p.parent.mkdir(exist_ok=True,parents=True)
            p.write_bytes(b)
        require(p.read_bytes().replace(b"\r\n",b"\n")==b,"mismatch in "+path)
    print("PASS | 8 reference tables | 64, 20, 2 assignments | 64 weighted samples x 64 sign patterns")
    print("p = 1/32, 1/10, 1. Mean-zero rejection rate = 53.1442%.")
    print("Frozen panel calls BH / BY = 4 / 0. One-sign sensitivity = 0 / 0.")

if __name__=="__main__":
    main()
