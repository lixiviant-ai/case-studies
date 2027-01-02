"""Independent second pass. Recompute mean CPMs as fractions, without importing the other script."""
import csv,sys
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter

if not __debug__: raise SystemExit('Run without -O')
if len(sys.argv)!=3: raise SystemExit("Usage: python verify_shortlist.py RAW_DIRECTORY RESULT_DIRECTORY")
src,out=map(Path,sys.argv[1:])
def load(p,sep=','):
    with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
counts=load(src/'pasilla_gene_counts.tsv','\t')
names=list(counts[0])[1:]
assert names==['untreated1','untreated2','untreated3','untreated4','treated1','treated2','treated3']
depths={n:sum(int(r[n]) for r in counts) for n in names}
genes={r['gene_id']:{n:F(int(r[n])*1000000,depths[n]) for n in names} for r in counts if sum(int(r[n])>=10 for n in names)>=3}
assert len(genes)==8148
master=load(out/'membership.csv')
scenarios=load(out/'focal.csv')
tables=load(out/'scenarios.csv')
checks=load(out/'confirmations.csv')
S={'untreated1','untreated2','treated1'}
S_wrong={'untreated1','untreated4','treated1'}
A=set(names)
T=set(names[4:])
def mean(x,s): return sum(x[q] for q in s)/len(s)
def local(x,s,L,method):
    if method=='ordinary_means': return mean(x,s)
    return (3*mean(x,s&L)+4*mean(x,s-L))/7
def code(a,b): return ((a>b)-(a<b))*(2 if max(a,b)>=min(a,b)*2 else 1)
for method in ('ordinary_means','fixed_layout_mix'):
    alt={r['case']:set(r['treated_ids'].split()) for r in scenarios if r['metric']==method}
    full=[s for k,s in alt.items() if k!='positional']
    assert len(full)==18 and len(set(map(frozenset,full)))==18
    assert all(len(s&S)==1 and len(s)==3 for s in full)
    assert alt['keyed']==T and alt['positional']==set(names[:3])
    swaps=[alt[f'single_{i}'] for i in range(1,7)]
    assert all(len(s^T)==2 for s in swaps)
    expected={r['gene_id']:r for r in master if r['metric']==method}
    summary={k:Counter() for k in alt}
    focal={}
    statuses=Counter()
    for gene,x in genes.items():
        t=local(x,T,S,method)
        u=local(x,A-T,S,method)
        base=code(t,u)
        assert (abs(base)==2)==(gene in expected)
        ds=[]
        for key,s in alt.items():
            L=S_wrong if key=='positional' else S
            v=local(x,s,L,method)
            w=local(x,A-s,L,method)
            if method=='ordinary_means' and key=='positional':
                assert v-w==-F(3,4)*(t-u)+F(7,12)*(u-x['untreated4'])
            h=code(v,w)
            assert base and h
            if gene=='FBgn0000071': focal[key]=v/w
            if key.startswith('single_'): ds.append(h)
            c=summary[key]
            c['reverse']+=h*base<0
            if abs(base)==2:
                c['both']+=h*base==-4
                c[base*h]+=1
        if gene in expected:
            r=expected[gene]
            assert int(r['flips_of_6'])==sum(d*base<0 for d in ds)
            assert int(r['same_and_ge2_of_6'])==sum(d==base for d in ds)
            assert int(r['opposite_ge2_of_6'])==sum(d==-base for d in ds)
            assert r['below2_scenario_numbers'].split()==[str(i+1) for i,z in enumerate(ds) if abs(z)<2]
            statuses['same_direction']+=all(d*base>0 for d in ds)
            statuses['always_strong_same']+=all(d==base for d in ds)
            statuses['ever_below']+=any(abs(d)<2 for d in ds)
    for r in tables:
        if r['metric']!=method: continue
        c=summary[r['case']]
        assert list(map(int,list(r.values())[3:]))==[c[q] for q in ['reverse','both',4,2,-2,-4]]
    for r in scenarios:
        if r['metric']==method: assert focal[r['case']]==F(r['exact_ratio'])
    for target in ['higher','at_least_twice','full_assignment']:
        def truth(key):
            if target=='higher':return focal[key]>1
            if target=='at_least_twice':return focal[key]>=2
            return alt[key]==T
        solutions={}
        for q in range(8):
            for confirmed in combinations(names,q):
                ok=[k for k,s in alt.items() if k!='positional' and all((i in s)==(i in T) for i in confirmed)]
                if all(truth(k) for k in ok):
                    solutions[' '.join(confirmed)]=(str(len(ok)),f'{float(min(focal[k] for k in ok)):.9f}')
            if solutions:break
        assert solutions=={r['agreed_ids']:(r['compatible_allocations'],r['min_focal_ratio']) for r in checks
                            if r['metric']==method and r['claim']==target}
    print(method,len(expected),'genes in keyed shortlist.',dict(statuses))
print('All 19 scenarios per estimand and minimum confirmation sets match the direct rational calculation.')
