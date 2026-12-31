"""Local comparison only for the two uncompressed, unedited, one-contrast example uploads.
Usage: python -B check_batch_reply.py full path/to/reply.json
       python -B check_batch_reply.py covered path/to/reply.json
       python -B check_batch_reply.py --self-test
No API calls. This checks numerical agreement, not service provenance, delivery or billing.
"""
import copy,hashlib,json,sys
from pathlib import Path
from fractions import Fraction as F
import reproduce as ref

def need(ok,why):
    if not ok: raise ValueError(why)
def reference(tag):
    need(tag in ('full','covered'),'Expected full or covered')
    U,C,hits,M,T,active,base=ref.read_input()
    B=U if tag=='full' else C
    Q=(base|{v[int(c)] for c,v in zip(ref.VIEW,active.values())})&B
    f=ref.EX/('batch_'+tag+'.json')
    inp=json.loads(f.read_text(encoding='utf-8'))
    need(inp==ref.inputs_for_batch(B,Q,T),'Example differs from reference')
    N,n=len(B),len(Q)
    p={t:ref.tail(N,n,len(G),len(G&Q)) for t,(d,G) in T.items()}
    return inp,hashlib.sha256(f.read_bytes()).hexdigest(),p,ref.adjust(p)
def compare(exp,r):
    inp,sha,p,q=exp
    ids=[a['id'] for a in inp['terms']]
    need(r['schema']=='lixiviant.functional.batch-ora.checked.v2','Unrecognized schema')
    need(r['source_sha256']==sha,'Source digest mismatch. Check exact uncompressed bytes.')
    need(r['taxon_id']==9606 and r['family_scope']=='per_contrast' and r['multiplicity']=='BH' and F(r['alpha'])==ref.CUT,'Different test or family')
    u=inp['universe']
    Q=set(inp['contrasts'][0])
    need(r['terms']==ids and r['universe']==u and r['query_sizes']==[len(Q)],'Input ID, order or query size mismatch')
    need(len(r['rows'])==len(ids) and r.get('contrast_background_sizes',[]) in ([],[len(u)]),'Wrong row count or universe')
    D=r['probability_scale']
    need(type(D)==int and D>0,'Invalid scale')
    nrej=0
    unknown=[]
    for t,term,row in zip(ids,inp['terms'],r['rows']):
        G=set(term['genes'])
        seen=row['observed']
        need(len(seen)==len(set(seen)) and all(type(i)==int and 0<=i<len(u) for i in seen),t+' invalid indices')
        need({u[i] for i in seen}==Q&G and row['members']==len(G),t+' membership mismatch')
        for name,x in [('p',p[t]),('adjusted',q[t])]:
            lo,hi=row[name]
            need(type(lo)==type(hi)==int and 0<=lo<=hi<=D and lo<=x*D<=hi,t+' '+name+' interval failure')
        decision='SIGNIFICANT' if 20*hi<=D else 'NON_SIGNIFICANT' if 20*lo>D else 'UNRESOLVED_BOUNDARY'
        need(row['decision']==decision,t+' decision conflicts with adjusted bounds')
        if decision=='UNRESOLVED_BOUNDARY': unknown.append(t)
        nrej+=decision=='SIGNIFICANT'
    return {'checked_terms':len(ids),'passing':nrej,'unresolved':unknown,'complete_local_agreement':not unknown}
def selftest():
    # Synthetic fixtures live in memory only. Never use a self-test result as evidence of a service run.
    for arm in ('full','covered'):
        exp=reference(arm)
        inp,sha,p,q=exp
        D=10**12
        def bounds(x): return [int(x*D),-((-x*D)//1)]
        def mk(t,g):
            return dict(members=len(g),observed=sorted(idx[a] for a in g if a in Q),p=bounds(p[t]),adjusted=bounds(q[t]),
                        decision='SIGNIFICANT' if q[t]<=ref.CUT else 'NON_SIGNIFICANT')
        Q=set(inp['contrasts'][0])
        idx={g:j for j,g in enumerate(inp['universe'])}
        r=dict(schema='lixiviant.functional.batch-ora.checked.v2',source_sha256=sha,
           taxon_id=9606,universe=inp['universe'],terms=list(p),family_scope='per_contrast',multiplicity='BH',alpha='1/20',
           query_sizes=[len(Q)],probability_scale=D,rows=[mk(t['id'],t['genes']) for t in inp['terms']])
        c=compare(exp,r)
        assert c['complete_local_agreement'] and c['passing']==(152 if arm=='full' else 82)
        broken=copy.deepcopy(r)
        broken['rows'][0]['p']=[0,0]
        try: compare(exp,broken)
        except ValueError: pass
        else: raise AssertionError('Missed bad probability')
        r['rows'][0].update(adjusted=[0,D],decision='UNRESOLVED_BOUNDARY')
        assert compare(exp,r)['unresolved']==r['terms'][:1]
    print('Synthetic comparator tests passed for both arms. No live result was read.')
if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O.')
    if sys.argv[1:]==['--self-test']: selftest()
    elif len(sys.argv)==3:
        try: result=compare(reference(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text(encoding='utf-8')))
        except (KeyError,TypeError,IndexError,ValueError) as e: raise SystemExit(f'Cannot claim parity. Inspect the input and reply schema. {e}')
        print(json.dumps(result,indent=2))
        if result['unresolved']: raise SystemExit(2)
    else: raise SystemExit(__doc__)
