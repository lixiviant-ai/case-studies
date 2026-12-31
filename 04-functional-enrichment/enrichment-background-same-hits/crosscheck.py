"""Numerical cross-check using a separate parser and SciPy. Run after reproduce.py."""
from pathlib import Path
import csv, itertools, json
from functools import lru_cache
import scipy, numpy as np
from scipy.stats import false_discovery_control as adjust, hypergeom
if not __debug__: raise SystemExit("Run without -O.")
R=Path(__file__).resolve().parent
I=R/'inputs'
O=R/'results'
def read(f,d=','):
    with f.open(encoding='utf-8',newline='') as f0: return list(csv.DictReader(f0,delimiter=d))
def tsv(name): return read(I/name,'\t')
def tab(name): return read(O/name)
univ=set((I/'universe.tsv').read_text(encoding='utf-8').splitlines()[1:])
status={r['source_id']:r['selected']=='1' for r in tsv('query.tsv')}
alt={s:[] for s in status if status[s]}
for r in tsv('mapping.tsv'):
    if r['source_id'] in alt: alt[r['source_id']].append(r['entity_id'])
terms={}
for line in (I/'pathways.gmt').read_text(encoding='utf-8').splitlines():
    ident,description,members=line.split('\t',2)
    terms[ident]=set(members.split('\t')).intersection(univ)
C=set().union(*terms.values())
G=list(terms.values())
T=list(terms)
assert len(T)==1564
P={r['id']:r for r in tab('paired_terms.csv')}
mask={r['id']:r for r in tab('pattern_masks.csv')}
K=np.array([len(g) for g in G])
fixed={v[0] for v in alt.values() if len(v)==1}
vary=[sorted(v) for s,v in sorted(alt.items()) if len(v)>1 and set(v)&C]
rest={sorted(v)[0] for s,v in alt.items() if len(v)>1 and not set(v)&C}
assert len(vary)==6
ncheck=0
common=set(terms)
for i,genes in enumerate(itertools.product(*vary)):
    selected=fixed|rest|set(genes)
    x=np.array([len(g&selected) for g in G])
    for tag,B in [('full',univ),('covered',C)]:
        p=hypergeom.sf(x-1,len(B),K,len(B&selected))
        for pol,keep in [('all',np.ones(len(T),dtype=bool)),('nonzero',x>0)]:
            bh=adjust(p[keep],method='bh')
            ids=np.flatnonzero(keep)
            expected=np.array([int(mask[T[j]][tag+'_'+pol][5:],16)>>i&1 for j in ids])
            assert np.array_equal(bh<=.05,expected)
            ncheck+=len(bh)
            if pol=='all':
                common&={T[j] for j in np.flatnonzero(bh<=.05)}
                if i==7:
                    np.testing.assert_allclose(bh,[float(P[t][tag+'_bh']) for t in T],rtol=1e-9,atol=1e-22)
                    np.testing.assert_allclose(p,[float(P[t][tag+'_p']) for t in T],rtol=1e-9,atol=1e-22)
                    example=json.loads((R/'examples'/('batch_'+tag+'.json')).read_text(encoding='utf-8'))
                    assert set(example['universe'])==B and set(example['contrasts'][0])==B&selected
                    assert {r['id']:set(r['genes']) for r in example['terms']}==terms
assert ncheck==398848 and len(common)==79
# Use the original without-replacement parameterization for the independent convolution.
@lru_cache(None)
def pmf(N,n,m):
    v=hypergeom.pmf(np.arange(0,m+1),N,m,n)
    assert abs(v.sum()-1)<1e-10
    return v
bins=tsv('bands.tsv')
bucket={r['entity_id']:int(r['octile']) for r in bins}
selected={r['entity_id'] for r in bins if status[r['source_id']]}
A={(r['background'],r['id']):r for r in tab('strata_terms.csv')}
small={(r['background'],int(r['bands'])):r for r in tab('size_rule_check.csv')}
nstr=0
low=1
optional=0
for domain,B in [('strict',set(bucket)),('strict_covered',set(bucket)&C)]:
    for h in (1,2,4,8):
        strata=[{g for g in B if 1+(bucket[g]-1)//(8//h)==z} for z in range(1,h+1)]
        margin=[(len(H),len(H&selected)) for H in strata]
        p=[]
        for g in G:
            dist=np.ones(1)
            for H,(N,n) in zip(strata,margin): dist=np.convolve(dist,pmf(N,n,len(H&g)))
            p.append(min(1.0,dist[len(g&B&selected):].sum()))
        p=np.array(p)
        adj=adjust(p,method='bh')
        low=min(low,float(np.min(np.abs(adj-.05))))
        for label,calc in [('p_',p),('bh_',adj)]:
            expected=[float(A[domain,t][label+str(h)]) for t in T]
            np.testing.assert_allclose(calc,expected,rtol=1e-9,atol=1e-22)
        assert np.array_equal(adj<=.05,[int(A[domain,t]['reject_'+str(h)]) for t in T])
        keep=np.array([len(g&B)>=10 for g in G])
        sm=adjust(p[keep],method='bh')
        assert sum(sm<=.05)==int(small[domain,h]['passing']) and len(sm)==1560
        common&={t for t,v in zip(T,adj) if v<=.05}
        nstr+=len(p)
        optional+=len(sm)
assert nstr==12512 and common=={r['id'] for r in tab('shortlist_58.csv')} and len(common)==58
print('SciPy',scipy.__version__,'NumPy',np.__version__)
print(f'{ncheck:,} mapping/background/family decisions and {nstr:,} one-to-one decisions agree.')
print(f'All {nstr:,} matched raw and adjusted one-to-one probabilities agree within rtol=1e-9, atol=1e-22.')
print(f'{optional:,} additional term tests checked by aggregate counts after size refiltering.')
print(f'Closest adjusted value to .05 in the eight one-to-one runs is {low:.10g} away.')
print('The 58 common term IDs match. No API requests were made.')
