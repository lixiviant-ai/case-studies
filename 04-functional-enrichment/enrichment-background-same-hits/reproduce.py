"""Offline reference for one case study. Python 3.10+, standard library only.
All calculations are local. No API, web access, R environment, or account is required.
"""
import csv, json, hashlib, itertools as it
from collections import defaultdict, Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod
from pathlib import Path
ROOT=Path(__file__).resolve().parent
SRC=ROOT/'inputs'
OUT=ROOT/'results'
EX=ROOT/'examples'
CUT=F(1,20)
VIEW="000111"
DIGESTS={
    "bands.tsv":"490754bdfc5b016aebbf6ae091bbc5ad4ab5ddc737afbd3c41700ed1342b0fa7",
    "mapping.tsv":"21b3ff9302fbf0b260616165ff86adb1bff78813d409e89e5243cc313f19ccaa",
    "universe.tsv":"bf028a2b5349a03656fceded98cb51b20839a124634efb16c676a7a1245424ee",
    "query.tsv":"706adbacdfa15f637ddc839186157f9e575de9ffe83cb97d5e8b1c2cb311d9ea",
    "pathways.gmt":"7922d45ffdb92353e17c7c7f0913b5a940c2d91d960806b7ecb49033483bb572",
    "request.json":"2e3fd340af813d4aeb3b75bad392e4c348cf4b13c4799732711211d06f1cb1be"}
def tsv(name,header=True):
    return list(csv.reader((SRC/name).read_text(encoding='utf-8').splitlines(),delimiter='\t'))[int(header):]
def save(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def store_json(path,obj):
    path.write_bytes((json.dumps(obj,ensure_ascii=False,sort_keys=True,separators=(',',':'))+'\n').encode())
def fmt(x):
    return f'{float(x):.14g}'
def read_input():
    for f,s in DIGESTS.items():
        if hashlib.sha256((SRC/f).read_bytes()).hexdigest()!=s: raise ValueError('Changed input '+f)
    U={r[0] for r in tsv('universe.tsv')}
    flags=dict(tsv('query.tsv'))
    hits={s for s,v in flags.items() if v=='1'}
    M=defaultdict(set)
    for s,g in tsv('mapping.tsv'): M[s].add(g)
    assert U==set().union(*M.values()) and set(M)==set(flags) and len(U)==14001 and len(hits)==3811
    assert len(flags)==13919 and len(tsv('mapping.tsv'))==14002
    terms={t:(desc,set(genes)&U) for t,desc,*genes in tsv('pathways.gmt',False)}
    C=set().union(*(v[1] for v in terms.values()))
    assert len(terms)==1564 and len(C)==7642 and all(10<=len(G)<=500 for d,G in terms.values())
    flat=[g for s in hits for g in M[s]]
    assert len(flat)==len(set(flat))==3833
    amb={s:sorted(M[s]) for s in sorted(hits) if len(M[s])>1}
    active={s:gs for s,gs in amb.items() if C.intersection(gs)}
    assert Counter(map(len,amb.values()))=={2:20,3:1} and prod(map(len,amb.values()))==3145728
    assert len(active)==6 and all(len(gs)==2 for gs in active.values())
    base={min(M[s]) for s in hits-active.keys()}
    assert len(base)==3805 and len(base&C)==2281
    return U,C,hits,M,terms,active,base

@lru_cache(4096)
def mass(N,n,K):
    """Integer coefficient array for the K pathway members' hits among n selected."""
    assert 0<=n<=N and 0<=K<=N
    lo=max(0,K-(N-n))
    hi=min(n,K)
    v=[0]*lo+[comb(n,lo)*comb(N-n,K-lo)]
    for j in range(lo,hi):
        q,r=divmod(v[-1]*(n-j)*(K-j),(j+1)*(N-n-K+j+1))
        assert not r
        v.append(q)
    den=comb(N,K)
    assert sum(v)==den
    return v,den

@lru_cache(100000)
def tail(N,n,K,k):
    v,den=mass(N,n,K)
    return F(sum(v[k:]),den)

def conditional(spec,k):
    """Independent samples at fixed stratum margins. No floating-point decisions."""
    v=[1]
    den=1
    for N,n,K in spec:
        if K==0: continue
        w,d=mass(N,n,K)
        z=[0]*(len(v)+len(w)-1)
        for i,a in enumerate(v):
            for j,b in enumerate(w): z[i+j]+=a*b
        v=z
        den*=d
    assert sum(v)==den
    return F(sum(v[k:]),den)
def adjust(p):
    m=len(p)
    order=sorted(p,key=p.get)
    best=F(1)
    a={}
    for r in range(m,0,-1):
        t=order[r-1]
        best=min(best,p[t]*m/r)
        a[t]=best
    return a
def passes(p):
    # Independent step-up implementation for all 64 patterns, including zero-hit diagnostic.
    order=sorted(p,key=p.get)
    m=len(p)
    r=max([0]+[i for i,t in enumerate(order,1) if 20*m*p[t].numerator<=i*p[t].denominator])
    return set(order[:r])
def state(a,b):
    return ('both' if b else 'first_only') if a else ('second_only' if b else 'neither')
def inputs_for_batch(U,Q,T):
    return dict(schema="lixiviant.functional.batch-ora.upload.v2",taxon_id=9606,
      universe=sorted(U),contrasts=[sorted(Q&U)],terms=[{'id':t,'genes':sorted(G)} for t,(d,G) in T.items()],
      family_scope='per_contrast',multiplicity='BH',alpha='0.05')
def mapping(U,C,hits,M,T,active,base):
    calls={}
    rows=[]
    focal={}
    pp={}
    zero_sets=set()
    focal_rows=[]
    bitsets=defaultdict(int)
    save(OUT/'choices.csv',[dict(source_id=s,choice_0=g[0],choice_1=g[1]) for s,g in active.items()])
    for seq in it.product((0,1),repeat=6):
        b=''.join(map(str,seq))
        Q=base|{opts[bit] for bit,opts in zip(seq,active.values())}
        k={t:len(Q&G) for t,(d,G) in T.items()}
        zero_sets.add(tuple(t for t in T if k[t]==0))
        assert len(Q)==3811
        row=dict(pattern='m'+b,selected_full=len(Q),selected_covered=len(Q&C))
        for tag,B in [('full',U),('covered',C)]:
            N,n=len(B),len(Q&B)
            p={t:tail(N,n,len(G),k[t]) for t,(d,G) in T.items()}
            a=adjust(p)
            R={t for t in T if a[t]<=CUT}
            assert passes(p)==R
            D=passes({t:p[t] for t in T if k[t]})
            assert R<=D
            calls[tag,b]=R
            row[tag]=len(R)
            row[tag+'_nonzero']=len(D)
            row[tag+'_family_flips']=len(R^D)
            for policy,choiceset in [('all',R),('nonzero',D)]:
                for t in choiceset: bitsets[t,tag,policy]|=1<<int(b,2)
            for t in ('R-HSA-114604','R-HSA-2219528','R-HSA-194138','R-HSA-1474244','R-HSA-163685'):
                focal_rows.append(dict(pattern='m'+b,background=tag,id=t,name=T[t][0],N=N,n=n,K=len(T[t][1]),k=k[t],
                    raw=fmt(p[t]),bh=fmt(a[t]),reject=int(t in R),nonzero_reject=int(t in D)))
            pp[tag,b]=a
            if b==VIEW:
                store_json(EX/('batch_'+tag+'.json'),inputs_for_batch(B,Q,T))
                focal[tag]=(k,p,a)
        r1,r2=calls['full',b],calls['covered',b]
        row.update(full_only=len(r1-r2),covered_only=len(r2-r1),changed=len(r1^r2))
        rows.append(row)
    assert len(zero_sets)==1 and len(next(iter(zero_sets)))==12
    save(OUT/'patterns.csv',rows)
    save(OUT/'focal_terms.csv',focal_rows)
    save(OUT/'pattern_masks.csv',[dict(id=t,**{tag+'_'+policy:f'mask_{bitsets[t,tag,policy]:016x}'
        for tag in ('full','covered') for policy in ('all','nonzero')}) for t in T])
    bits=[r['pattern'][1:] for r in rows]
    assert len(bits)==64 and all(calls['covered',b]<=calls['full',b] for b in bits)
    assert [min(r['changed'] for r in rows),max(r['changed'] for r in rows)]==[65,70]
    pins=[b for b in bits if b.endswith('0111')]
    assert len(pins)==4
    for tag,expected in [('full',152),('covered',82)]:
        assert all(calls[tag,b]==calls[tag,VIEW] and len(calls[tag,b])==expected for b in pins)
    paired=[]
    for t,(desc,G) in T.items():
        k=focal['full'][0][t]
        row=dict(id=t,name=desc,K=len(G),k=k)
        for tag in ['full','covered']:
            v={b:pp[tag,b][t] for b in bits}
            lo,hi=min(v,key=v.get),max(v,key=v.get)
            row.update({tag+'_p':fmt(focal[tag][1][t]),tag+'_bh':fmt(focal[tag][2][t]),
                        tag+'_passing_patterns':sum(t in calls[tag,b] for b in bits),
                        tag+'_min_bh':fmt(v[lo]),tag+'_min_pattern':'m'+lo,
                        tag+'_max_bh':fmt(v[hi]),tag+'_max_pattern':'m'+hi})
        row['pattern_m000111']=state(t in calls['full',VIEW],t in calls['covered',VIEW])
        row['switch_patterns']=sum(t in (calls['full',b]^calls['covered',b]) for b in bits)
        paired.append(row)
    save(OUT/'paired_terms.csv',paired)
    d=dict(terms=len(T),patterns=len(bits),full_only_min=min(r['changed'] for r in rows),
        full_only_max=max(r['changed'] for r in rows),switch_every=sum(r['switch_patterns']==64 for r in paired),
        switch_ever=sum(r['switch_patterns']>0 for r in paired),
        both_every=sum(r['covered_passing_patterns']==64 for r in paired),
        neither_every=sum(r['full_passing_patterns']==0 for r in paired),
        fixed_example=next(r for r in rows if r['pattern']=='m'+VIEW),
        fixed_split=dict(Counter(r['pattern_m000111'] for r in paired)))
    assert (d['switch_every'],d['switch_ever'],d['both_every'],d['neither_every'])==(63,73,79,1412)
    return d

def stratification(U,C,hits,M,T):
    band={g:int(h) for s,g,h in tsv('bands.tsv')}
    H=set(band)
    count=Counter(g for v in M.values() for g in v)
    one={s:next(iter(v)) for s,v in M.items() if len(v)==1 and count[next(iter(v))]==1}
    assert len(one)==len(H)==13837 and set(one.values())==H
    tile={one[s] for s in hits if s in one}
    assert len(tile)==3790
    bands=[]
    stats=[]
    report=[]
    smaller=[]
    panels=[]
    for domain,B in [('strict',H),('strict_covered',H&C)]:
        Q=tile&B
        family={t:(desc,G&B) for t,(desc,G) in T.items()}
        assert all(G for desc,G in family.values())
        k={t:len(G&Q) for t,(_,G) in family.items()}
        records={t:dict(background=domain,id=t,name=d,K=len(G),k=k[t]) for t,(d,G) in family.items()}
        for h in [1,2,4,8]:
            strata=[{g for g in B if (band[g]-1)*h//8==z} for z in range(h)]
            info=[(len(S),len(S&Q)) for S in strata]
            for z,(N,n) in enumerate(info):
                bands.append(dict(background=domain,bands=h,band=z+1,N=N,n=n,selected_fraction=fmt(F(n,N))))
            p={}
            for t,(desc,G) in family.items():
                spec=tuple((N,n,len(G&S)) for S,(N,n) in zip(strata,info))
                p[t]=conditional(spec,k[t])
                if h==1: assert p[t]==tail(len(B),len(Q),len(G),k[t])
                records[t]['expected_'+str(h)]=fmt(sum(F(n*K,N) for N,n,K in spec))
                records[t]['p_'+str(h)]=fmt(p[t])
            a=adjust(p)
            selected={t for t in a if a[t]<=CUT}
            assert selected==passes(p)
            if h==1: baseline=selected
            panels.append(selected)
            rescreen=passes({t:p[t] for t,(desc,G) in family.items() if len(G)>=10})
            smaller.append(dict(background=domain,bands=h,m=1560,passing=len(rescreen),
                 removed_old_passes=len(selected-rescreen),new_passes=len(rescreen-selected)))
            for t in family:
                records[t]['bh_'+str(h)]=fmt(a[t])
                records[t]['reject_'+str(h)]=int(t in selected)
            stats.append(dict(background=domain,bands=h,N=len(B),n=len(Q),family=len(family),rejections=len(selected),
              retained=len(selected&baseline),lost=len(baseline-selected),gained=len(selected-baseline),neither=len(family)-len(selected|baseline),
              below_original_size_filter=sum(len(G)<10 for _,G in family.values())))
        report.extend(records.values())
    save(OUT/'strata_terms.csv',report)
    save(OUT/'strata_counts.csv',stats)
    save(OUT/'strata_rates.csv',bands)
    save(OUT/'size_rule_check.csv',smaller)
    check_against={r['id']:r for r in csv.DictReader((OUT/'paired_terms.csv').read_text(encoding='utf-8').splitlines())}
    joint=[]
    for t,(d,G) in T.items():
        p=check_against[t]
        by_bg=(int(p['full_passing_patterns']),int(p['covered_passing_patterns']))
        if by_bg==(64,64): label='passes_both'
        elif by_bg==(0,0): label='passes_neither'
        elif by_bg==(64,0): label='background_only'
        elif by_bg[1]==0: label='full_depends_on_mapping'
        elif by_bg[0]==64: label='covered_depends_on_mapping'
        else: raise AssertionError('Unexpected classification')
        joint.append(dict(id=t,name=d,main_class=label,all_128=int(label=='passes_both'),
            strict_uniform=int(t in panels[0]),strict_quartiles=int(t in panels[2]),
            covered_uniform=int(t in panels[4]),covered_quartiles=int(t in panels[6]),
            all_8_strict=int(all(t in a for a in panels)),all_136=int(label=='passes_both' and all(t in a for a in panels))))
    save(OUT/'decision_ledger.csv',joint)
    save(OUT/'shortlist_58.csv',[r for r in joint if r['all_136']])
    assert len((panels[0]-panels[2])&(panels[0]-panels[4]))==59
    assert len(set.intersection(*panels))==sum(x['all_136'] for x in joint)==58
    assert (len(panels[0]),len(panels[2]),len(panels[0]&panels[2]))==(143,69,68)
    assert panels[2]-panels[0]=={'R-HSA-5669034'}
    assert all(r['below_original_size_filter']==4 for r in stats)
    return stats

def checks():
    assert tail(20,5,3,0)==1 and tail(20,5,3,4)==0 and tail(15,15,7,7)==1
    assert passes({'u':F(1,20)})=={'u'}
    assert passes({'a':F(1,20),'b':F(1,20),'c':F(1)})==set()
    assert passes({'a':F(1,20),'b':F(1,20)})=={'a','b'}
    # Independent four-person stratum enumeration, including degenerate support.
    for n,N in [(3,4),(1,4),(0,4)]:
        for k in range(6):
            cases=[len(set(x)&{0,1,2})+len(set(y)&{0,1}) for x in it.combinations(range(N),n)
                 for y in it.combinations(range(5),2)]
            assert conditional(((N,n,3),(5,2,2)),k)==F(sum(z>=k for z in cases),len(cases))
    # A synthetic pathway with the expected overlap under different selection rates.
    u=tail(100,50,20,16)
    s=conditional(((50,40,20),(50,10,0)),16)
    assert u<CUT<s and conditional(((100,50,20),),16)==u
    return dict(uniform=fmt(u),conditional=fmt(s))
if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O.')
    OUT.mkdir(exist_ok=True)
    EX.mkdir(exist_ok=True)
    U,C,hits,M,T,active,base=read_input()
    summary={'synthetic':checks(),'main':mapping(U,C,hits,M,T,active,base),
        'one_to_one':stratification(U,C,hits,M,T)}
    store_json(OUT/'summary.json',summary)
    print(json.dumps(summary,indent=2))
