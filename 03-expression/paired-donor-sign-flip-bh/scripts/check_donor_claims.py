"""Offline consistency checks from the published per-gene integer tails, plus small exact tests.
Standard library only. Use reproduce.py to test counts, size factors and the upstream hashes.
"""
import sys
import csv
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import product
from math import ceil
from functools import lru_cache
from bh_margin import audit

if not __debug__:
    raise RuntimeError('Run without optimization so assertions are active.')
root = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'tables'

def table(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def rank(tails, denom):
    m=len(tails)
    return max((i for i,t in enumerate(sorted(tails),1) if 20*m*t<=i*denom),default=0)


rows=table('gene_tails')
genes=[r['gene'] for r in rows]
assert len(rows)==len(set(genes))==10029
m=len(rows)
om={r['run']:r for r in table('omissions')}
ed={r['run']:r for r in table('reassignments')}
a={k:[int(r[k]) for r in rows] for k in [*om,*ed]}
assert len(a)==23 and len(om)==17
indices={g:i for i,g in enumerate(genes)}
head=a['full']
assert all(F(r['p'])==F(t,256) for r,t in zip(rows,head))
g1={i for i,t in enumerate(head) if t==2}
g2={i for i,t in enumerate(head) if t==4}
orig=g1|g2
assert(len(g1),len(g2),len(orig))==(2464,675,3139)
assert sum(int(rows[i]['full_direction'])==1 for i in g1)==1298
tiers=table('tiers')
focal={(r['run'],r['gene']):r for r in table('markers')}
for k,ts in a.items():
    n=128 if k.startswith(('fixed','refit')) else 256
    assert all(2<=t<=n and t%2==0 for t in ts)
    calls=rank(ts,n)
    hist=Counter(ts)
    level_rows=[r for r in tiers if r['run']==k]
    assert len(hist)==len(level_rows)
    cumul=0
    for t,r in zip(sorted(hist),level_rows):
        cumul+=hist[t]
        assert F(r['p'])==F(t,n)
        assert (hist[t],cumul,ceil(F(20*m*t,n)))==tuple(int(r[z]) for z in ('tied','cumulative','required'))
        assert cumul-int(r['required'])==int(r['margin'])
        assert int(r['qualifies_here'])==int(int(r['margin'])>=0)
        assert int(r['rejected_by_BH'])==int(cumul<=calls)
    adjusted=F(1)
    adj={}
    for r in reversed(level_rows):
        adjusted=min(adjusted,m*F(r['p'])/int(r['cumulative']))
        assert F(r['adjusted_fraction'])==adjusted
        adj[F(r['p'])]=adjusted
    keep={i for i,t in enumerate(ts) if adj[F(t,n)]<=F(1,20)}
    assert len(keep)==calls
    for g in ['ISG15','IFIT1','MX1','STAT1','C1QB','JUN','CXCL16','TMEM176B','MYL6','TMSB4X','RIN1']:
        j=indices[g]
        z=focal[(k,g)]
        assert F(z['p'])==F(ts[j],n) and abs(float(z['bh_adjusted'])-float(adj[F(ts[j],n)]))<1e-11
        assert int(z['called'])==int(j in keep)
        if k in om and g in ['ISG15','IFIT1','MX1','STAT1']:
            assert int(z['positive'])==int(om[k]['pairs']) and ts[j]==2
    if k in om:
        r=om[k]
        assert calls==int(r['BH_calls'])==(3139 if k=='full' else 0)
        best={i for i,t in enumerate(ts) if t==2}
        assert (len(best),len(g1&best),len(g2&best),len(best-orig))==tuple(
            int(r[z]) for z in ['at_min','from_first','from_second','from_others'])
        assert sum(20*t<=n for t in ts)==int(r['raw_le_005'])
        assert sum(20*ts[i]<=n for i in orig)==int(r['original_raw_le_005'])
        assert abs(float(r['min_adjusted'])-float(adjusted))<1e-11
        if k!='full':
            assert len(best)<=2852<3135 and int(r['raw_le_005'])<=4029<6269
        if k.startswith('fixed'):
            assert all(u<=v for u,v in zip(ts,head))
            assert all(ts[i]<=4 for i in orig)
    else:
        r=ed[k]
        lost=orig-keep
        same={i for i in lost if ts[i]==head[i]}
        assert (calls,len(lost),len(keep-orig),len(same))==tuple(int(r[z]) for z in ('BH_calls','lost','gained','lost_same_raw'))
        second={i for i,t in enumerate(ts) if t<=4}
        assert (len(orig-second),len(second-orig))==(int(r['leave_1_64']),int(r['enter_1_64']))
        if k=='jun61_refit':
            unch={genes[i] for i in same if rows[i]['jun61_same_16_counts']=='1'}
            assert (calls,len(lost),len(keep-orig),len(same),len(unch))==(2467,682,10,565,196)
            assert unch=={v['gene'] for v in table('unchanged_losses')} and 'C1QB' in unch
            assert len(second)==3127 and len(orig-second)==79 and len(second-orig)==67
for arm,common,failures,first in [('fixed',3139,0,2464),('refit',3129,13,2420)]:
    runs=[a[arm+str(i)] for i in range(1,9)]
    assert sum(all(col[i]<=6 for col in runs) for i in orig)==common
    assert sum(sum(col[i]>6 for col in runs) for i in orig)==failures
    assert sum(all(col[i]==2 for col in runs) for i in g1)==first
    rec=next(r for r in table('retention') if r['normalization']==arm)
    assert tuple(int(rec[c]) for c in ('all_eight_raw','failures_over_eight_runs','all_eight_first_group_still_at_min'))==(common,failures,first)
assert all(sum(a['fixed'+str(j)][i]==2 for j in range(1,9))==1 for i in g2)
assert (head[indices['C1QB']],a['fixed2'][indices['C1QB']],a['jun61_refit'][indices['C1QB']])==(4,2,4)
assert [int(om['refit'+str(j)]['at_min']) for j in range(1,9)]==[2637,2699,2565,2685,2852,2624,2662,2674]
assert [int(om['fixed'+str(j)]['at_min']) for j in range(1,9)]==[2635,2698,2563,2683,2815,2623,2626,2660]
assert rank([(t+3)//4 for t in head],64)==3139
assert [rank(head+[256]*j,256) for j in [15,16]]==[3139,2464]
assert [int(c['BH_calls']) for c in table('controls')]==[3139,3139,3139,2464]
assert audit([F(1,25),F(1,20)])[0]==2  # First rank misses. The second rescues both.
assert audit([F(1,4)]*3)[0]==0
assert audit([F(0),F(1)])[0]==1
assert all(len(r['refilter_mask'])==9 and r['refilter_mask'][0]=='b' and set(r['refilter_mask'][1:])<=set('01') for r in rows)
subs=table('refiltered')
assert [int(r['eligible']) for r in subs]==[9856,9923,9497,9790,9918,9750,9765,9865]
for j,r in enumerate(subs,1):
    ix=[i for i,b in enumerate(rows) if b['refilter_mask'][j]=='1']
    tails=[a['refit'+str(j)][i] for i in ix]
    assert len(ix)==int(r['eligible']) and len(orig-set(ix))==int(r['original_calls_filtered'])
    assert tails.count(2)==int(r['at_1_64']) and int(r['need'])==ceil(F(20*len(ix),64))
    assert rank(tails,128)==int(r['BH_calls'])==0
    assert abs(float(r['min_adjusted'])-min(len(ix)*v/(128*k) for k,v in enumerate(sorted(tails),1)))<1e-11
print('PASS. Recomputed 23 ordinary BH decisions per gene from the supplied tails.')
print('PASS. The eight refiltered families also returned zero calls.')
print('3,139 baseline calls, 0 after every omission. Shared raw passes = 3,139 fixed and 3,129 refit.')
print('JUN61 refit = 682 losses and 10 gains. Of the losses, 196 have equal raw p and flagged equal counts.')


@lru_cache(None)
def exact(d):
    obs=abs(sum(d))
    return F(sum(abs(sum(x*s for x,s in zip(d,sign)))>=obs for sign in product([-1,1],repeat=len(d))),2**len(d))


cases=0
for n in range(2,6):
    for d in product(range(-2,3),repeat=n):
        for j in range(n):
            short=d[:j]+d[j+1:]
            assert exact(short)<=2*exact(d)
            if exact(d)<F(1,2):
                assert sum(d)*sum(short)>0
            cases+=1
print(f'PASS. {cases:,} small integer deletions, including zeros and ties. These tests supplement the analytical bound.')
