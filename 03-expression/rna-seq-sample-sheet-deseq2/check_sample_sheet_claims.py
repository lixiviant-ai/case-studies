"""Recompute public pasilla sensitivity results, including the targeted label check.

Run python -B check_sample_sheet_claims.py raw rebuilt
Supply the two original, unchanged source files. No network, R, API or third-party packages.
"""
import csv
import hashlib
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

PINS = {
    "pasilla_gene_counts.tsv": "ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad",
    "pasilla_sample_annotation.csv": "1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745"
}
FOCAL = "FBgn0000071"
U = frozenset(range(7))

def load(raw):
    for file, expected in PINS.items():
        if hashlib.sha256((raw/file).read_bytes()).hexdigest() != expected:
            raise ValueError("Check source version and original line endings for " + file)
    with (raw/'pasilla_sample_annotation.csv').open(newline='', encoding='utf8') as f:
        md = list(csv.DictReader(f))
    with (raw/'pasilla_gene_counts.tsv').open(newline='',encoding='utf8') as f:
        rd=csv.reader(f,delimiter='\t')
        ids=next(rd)[1:]
        counts={r[0]:tuple(map(int,r[1:])) for r in rd}
    assert len(counts)==14599 and len(set(ids))==len(ids)==len(md)==7
    m={r['file'].removesuffix("fb"):r for r in md}
    assert set(ids)==set(m)
    keyed=[m[i] for i in ids]
    def labels(rows,key,value):
        return frozenset(i for i,r in enumerate(rows) if r[key]==value)
    T, P=[labels(r,'condition','treated') for r in (keyed,md)]
    S, SP=[labels(r,'type','single-read') for r in (keyed,md)]
    assert (T,P,S,SP)==({4,5,6},{0,1,2},{0,1,4},{0,3,4})
    return ids, counts, T, P, S, SP

def table(folder,file,cols,rows):
    with (folder/file).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)

def labels(x,ids):
    return ' '.join(ids[j] for j in sorted(x))

def contrast(a,b):
    # Input is a pair of means on an arbitrary common scale. Test exact inequalities.
    return (a>b)-(a<b), int(a>=2*b or b>=2*a) if a!=b else 0, int(min(a,b)==0)

def main(raw,out):
    if not __debug__:
        raise ValueError("Use Python with assertions enabled")
    ids, counts, T, P, S, SP=load(raw)
    out.mkdir(parents=True,exist_ok=True)
    depth=tuple(map(sum,zip(*counts.values())))
    unit=math.lcm(*depth)
    scale=[unit//d for d in depth]
    options=[frozenset(a) for a in itertools.combinations(U,3) if len(S&set(a))==1]
    singles=sorted([a for a in options if len(a^T)==2],key=lambda a:sorted(a^T))
    assert Counter(len(a^T) for a in options)=={0:1,2:6,4:9,6:2} and P not in options
    scenarios=[T]+singles+[a for a in options if len(a^T)>2]+[P]
    assert len(set(scenarios))==19
    # In each condition the pooled score uses its own observed layout mix.
    # Standardization uses 3/7 single-read and 4/7 paired-end in both arms.
    # Coefficients are integers on a common scale within each method.
    def coeffs(group,layout,standard):
        if not standard:
            return [int(i in group)*12//len(group) for i in range(7)]
        return [0 if i not in group else
                (6//len(group&layout) if i in layout else 8//len(group-layout)) for i in range(7)]
    def scores(x,W):
        return tuple(sum(v*w for v,w in zip(x,col)) for col in W)
    primary={g for g,x in counts.items() if sum(v>=10 for v in x)>=3}
    assert len(primary)==8148
    matrix_qc=[]
    for name,indices in [('full',U),('confounded',{0,1,5,6})]:
        m=[{row[i] for i in indices} for row in counts.values()]
        matrix_qc.append([name,len(indices),len(m)*len(indices),sum(r=={0} for r in m),sum(len(r)==1 for r in m)])
    assert matrix_qc==[['full',7,102193,2240,2240],['confounded',4,58396,2697,2712]]
    table(out,'matrix_qc.csv','case libraries cells all_zero constant',matrix_qc)
    summary=[]; byswap=[]; track=[]; foc=[]; confirmations=[]; filters=[]
    for standard in (False,True):
        name='fixed_layout_mix' if standard else 'ordinary_means'
        weights=[(coeffs(a,SP if a==P else S,standard),coeffs(U-a,SP if a==P else S,standard))
                 for a in scenarios]
        classes=Counter()
        sw=[Counter() for _ in scenarios]
        hist=Counter()
        all_six=[]; large_ids=[]; focal_ratios=[]
        filt={k:Counter() for k in [1,3,4,7]}
        for gene,row in counts.items():
            x=[v*w for v,w in zip(row,scale)]
            n=sum(v>=10 for v in row)
            y=scores(x,weights[0]); z=scores(x,weights[-1])
            d,high,zero=contrast(*y)
            e,hi,empty=contrast(*z)
            for k,q in filt.items():
                if n>=k:
                    q['keep']+=1
                    q['reverse']+=d*e<0
                    if d*e<0 and high and hi:
                        q['strong']+=1
                        q['zero']+=bool(zero or empty)
            if gene not in primary:
                continue
            pairs=[scores(x,W) for W in weights]
            states=[contrast(*p) for p in pairs]
            if gene==FOCAL:
                focal_ratios=[F(a,b) for a,b in pairs]
            assert all(t[0]!=0 for t in states)
            for a,s,c in zip(scenarios,states,sw):
                rev=d*s[0]<0
                c['reverse']+=rev
                c['both']+=bool(rev and high and s[1])
                if high:
                    c['hold' if not rev and s[1] else 'same_small' if not rev else
                      'reverse_big' if s[1] else 'reverse_small']+=1
            six=states[1:7]
            revs=sum(d*s[0]<0 for s in six)
            opposite_big=sum(d*s[0]<0 and s[1] for s in six)
            holds=sum(d*s[0]>0 and s[1] for s in six)
            hist[revs]+=1
            if revs==6: all_six.append(gene)
            if high:
                category=('reverse_big' if opposite_big else 'reverse_only_smaller' if revs else
                          'always_same_and_large' if holds==6 else 'same_but_smaller')
                classes[category]+=1
                if opposite_big: large_ids.append(gene)
                classes['initial']+=1
                classes['ever_below']+=any(not s[1] for s in six)
                track.append([name,gene,category,revs,holds,opposite_big,
                              ' '.join(str(j) for j,s in enumerate(six,1) if not s[1])])
        for k,q in filt.items():
            filters.append([name,k,q['keep'],q['reverse'],q['strong'],q['zero']])
        if not standard:
            assert [r[2:] for r in filters]==[[8781,7432,232,4],[8148,6912,147,0],
                                             [7920,6732,131,0],[7456,6337,85,0]]
            assert [hist[i] for i in range(7)]==[1994,1878,2498,1338,388,49,3]
            assert set(all_six)=={'FBgn0030109','FBgn0037489','FBgn0261530'}
            assert set(large_ids)=={'FBgn0052700','FBgn0052939','FBgn0053868','FBgn0259740'}
        expected=[293,236,52,5,0,292] if standard else [284,244,36,4,0,284]
        values=[classes[k] for k in ('initial','same_but_smaller','reverse_only_smaller',
                                     'reverse_big','always_same_and_large','ever_below')]
        assert values==expected,(values,expected)
        summary.append([name,*values,8148-hist[0]])
        for i,(a,s,r) in enumerate(zip(scenarios,sw,focal_ratios)):
            label='positional' if a==P else 'keyed' if a==T else ('single_'+str(i) if i<=6 else 'other_'+str(i))
            byswap.append([name,label,labels(a^T,ids),s['reverse'],s['both'],s['hold'],s['same_small'],s['reverse_small'],s['reverse_big']])
            foc.append([name,label,labels(a,ids),str(r),f'{float(r):.9f}'])
        for label,goal in [('higher',lambda a,r:r>1),('at_least_twice',lambda a,r:r>=2),
                           ('full_assignment',lambda a,r:a==T)]:
            passing=[]
            for size in range(8):
                for Q in itertools.combinations(range(7),size):
                    keep=[(a,r) for a,r in zip(scenarios[:-1],focal_ratios[:-1]) if not (set(Q)&(a^T))]
                    if all(goal(a,r) for a,r in keep):
                        passing.append((Q,len(keep),min(r for a,r in keep)))
                if passing: break
            if label=='at_least_twice':
                assert size==(3 if standard else 2)
                if not standard:assert [q for q,n,r in passing]==[(4,6)]
            if label=='full_assignment':assert size==3 and len(passing)==2
            for q,n,r in passing:
                confirmations.append([name,label,size,labels(q,ids),n,f'{float(r):.9f}'])
    table(out,'shortlist.csv','metric keyed_ge2x same_direction_but_ever_below_2x reverses_never_strong_opposite reverses_strongly same_and_ge2x_all_six ever_below_2x any_reversal_of_8148',summary)
    table(out,'scenarios.csv','metric case changed_condition_ids reversals_of_8148 both_strong_of_8148 retained_same_ge2 same_below2 opposite_below2 opposite_ge2',byswap)
    table(out,'membership.csv','metric gene_id class flips_of_6 same_and_ge2_of_6 opposite_ge2_of_6 below2_scenario_numbers',track)
    table(out,'filters.csv','metric k included opposite opposite_both_ge2 any_zero_among_strong',filters)
    table(out,'focal.csv','metric case treated_ids exact_ratio displayed_ratio',foc)
    table(out,'confirmations.csv','metric claim minimum agreed_ids compatible_allocations min_focal_ratio',confirmations)
    print('Verified both mean definitions. Seven tables written to',out)
    for x in summary:print(*x)

if __name__=='__main__':
    if len(sys.argv)!=3: sys.exit("Usage: python check_sample_sheet_claims.py RAW_DIRECTORY OUTPUT_DIRECTORY")
    main(Path(sys.argv[1]), Path(sys.argv[2]))
