"""Check the small-design bounds for ordinary mean CPM and exact threshold decisions.
Use after check_sample_sheet_claims.py has authenticated the two input files.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys
from check_sample_sheet_claims import load

if not __debug__:
    raise SystemExit('Do not disable assertions')
if len(sys.argv) != 2:
    raise SystemExit('Usage: python -B check_bounds.py RAW_DIRECTORY')
ids, counts, treated, _, single, _ = load(Path(sys.argv[1]))
assert ids==['untreated1','untreated2','untreated3','untreated4','treated1','treated2','treated3']
depths=list(map(sum,zip(*counts.values())))
swaps=[(i,j) for i in range(4) for j in (4,5,6) if (i in single)==(j in single)]
assert swaps==[(0,4),(1,4),(2,5),(2,6),(3,5),(3,6)]

def fractions(x):
    # CPM vector converted to a distribution over the seven libraries for this gene.
    p=[F(y)/sum(x) for y in x]
    s=sum(p[4:])
    z=[s+p[i]-p[j] for i,j in swaps]
    a,b=sum(z[:2])/2,sum(z[2:])/4
    assert min(z)<=min(a,b)<=(a+2*b)/3<=(s+1)/3
    assert max(z)>=max(a,b)>=(a+b)/2>=(s+1)/4
    return s,z,a,b

# Both bounds are attained, so changing either cutoff would discard a feasible vector.
for v,s0,z0 in [([0,0,1,1,2,3,3], F(4,5), F(3,5)),
                ([3,3,2,2,1,0,0], F(1,11), F(3,11))]:
    s,z,_,_=fractions(v)
    assert s==s0 and z==[z0]*6

c=Counter()
sweep={F(3,2):[0,0,0],F(2):[0,0,0],F(3):[0,0,0]}
near={}
for g,row in counts.items():
    if sum(n>=10 for n in row)<3:continue
    x=[F(n,d) for n,d in zip(row,depths)]
    s,z,a,b=fractions(x)
    assert s!=F(3,7) and all(w!=F(3,7) for w in z)
    if all((s-F(3,7))*(w-F(3,7))<0 for w in z):
        r=4*s/(3*(1-s))
        near[g]=round(float(max(r,1/r)),3)
    for cutoff, totals in sweep.items():
        high=s>F(3,7)
        def qualifies(r):
            return 4*r>=cutoff*3*(1-r) if high else 3*(1-r)>=cutoff*4*r
        if qualifies(s):
            totals[0]+=1
            totals[1]+=all((w>F(3,7))==high for w in z)
            totals[2]+=all(qualifies(w) for w in z)
    c['after']+=z[1]>=F(3,5) or z[1]<=F(3,11)
    if s>=F(3,5):
        assert 0<s<1
        c['treated']+=1
        c['ruled_out_t']+=s<F(4,5)
        assert min(a,b)<F(3,5)
    elif s<=F(3,11):
        assert 0<s<1
        c['untreated']+=1
        c['ruled_out_u']+=s>F(1,11)
        assert max(a,b)>F(3,11)
    else:
        c['new']+=z[1]>=F(3,5) or z[1]<=F(3,11)
        continue
    assert any(F(3,11)<w<F(3,5) for w in z)
assert [c[k] for k in ['treated','untreated','ruled_out_t','ruled_out_u','after','new']]==[169,115,157,108,46,18]
assert list(sweep.values())==[[846,592,31],[284,244,0],[105,97,0]]
for cutoff, totals in sweep.items():
    print('Threshold, original list, kept direction, kept both in all six:',cutoff,*totals)
assert near=={'FBgn0030109':1.011,'FBgn0037489':1.006,'FBgn0261530':1.021}
print('Treated high: 157/169 ruled out from the starting ratio alone.')
print('Untreated high: 108/115 ruled out from the starting ratio alone.')
print('Both cutoffs attained on constructed vectors. Layout averages rule out all 284.')
print('Direct enumeration also confirms an absolute gap below twofold for each of the 284.')
print('L02/L03: 46 at or above twofold after the exchange, 18 new. All-six sign flips:',near)

