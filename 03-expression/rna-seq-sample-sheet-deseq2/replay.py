"""Offline, fixture-specific study reconstruction. Standard library, Python 3.10+."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import lcm
import csv, hashlib
from design_check import inspect, read_sheet

BASE=Path(__file__).resolve().parent
OUT=BASE/'results'
EX=BASE/'examples'
PINS={'pasilla_gene_counts.tsv':'ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad',
      'pasilla_sample_annotation.csv':'1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745'}

def write(path, fields, rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n',delimiter='\t' if path.suffix=='.tsv' else ',')
        w.writerow(fields.split())
        w.writerows(rows)

def checked_load():
    for name,pin in PINS.items():
        src=BASE/'raw'/name
        if not src.is_file():
            raise FileNotFoundError(
                f"Missing raw/{name}. Run 'python -B fetch_pasilla.py' first to fetch and verify the pinned source files."
            )
        if hashlib.sha256(src.read_bytes()).hexdigest()!=pin:
            raise ValueError("Changed pasilla source bytes: "+name)
    with (BASE/'raw/pasilla_gene_counts.tsv').open(newline='') as f:
        rd=csv.reader(f,delimiter='\t')
        ids=next(rd)[1:]
        genes={r[0]:list(map(int,r[1:])) for r in rd}
    with (BASE/'raw/pasilla_sample_annotation.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    mapped=[r['file'].removesuffix('fb') for r in rows]
    assert all(r['file'].endswith('fb') for r in rows)
    assert len(set(mapped))==len(mapped)==len(ids)==len(set(ids))==7 and set(ids)==set(mapped)
    assert len(genes)==14599 and all(len(v)==7 and min(v)>=0 for v in genes.values())
    return ids,genes,rows,mapped

def replay():
    if not __debug__: raise RuntimeError("Run without -O")
    OUT.mkdir(exist_ok=True)
    ids,genes,rows,mapped=checked_load()
    ix=[mapped.index(k) for k in ids]
    assert ix==[3,4,5,6,0,1,2]
    fields='sample_id batch condition'
    source=[(k,r['type'],r['condition']) for k,r in zip(mapped,rows)]
    keyed=[source[i] for i in ix]
    bad=[(s,b,c) for s,(_,b,c) in zip(ids,source)]
    assert Counter(t[1:] for t in keyed)==Counter(t[1:] for t in bad)
    assert [sum(x[i]!=y[i] for x,y in zip(keyed,bad)) for i in (1,2)]==[2,6]
    for name,data in [('keyed',keyed),('reordered',source),('false_positional',bad),
                      ('duplicate',keyed[:-1]+[keyed[0]]),('missing',keyed[:-1])]:
        write(EX/(name+'.tsv'),fields,data)
    write(OUT/'crosswalk.csv','sample_id source_row_1based original_file keyed_condition positional_condition keyed_layout positional_layout',
          [(s,j+1,rows[j]['file'],c,y,b,z) for (s,b,c),(_,z,y),j in zip(keyed,bad,ix)])
    # Keep the original full library depths, including low-count rows.
    depths=[sum(z) for z in zip(*genes.values())]
    unit=lcm(*depths)
    steps=[unit//d for d in depths]
    scaled={g:[a*b for a,b in zip(x,steps)] for g,x in genes.items()}
    ge={g:sum(i>=10 for i in x) for g,x in genes.items()}
    use=[g for g in genes if ge[g]>=3]
    good={i for i,t in enumerate(keyed) if t[2]=='treated'}
    pos={i for i,t in enumerate(bad) if t[2]=='treated'}
    singles={i for i,t in enumerate(keyed) if t[1]=='single-read'}
    def effect(g,sel):
        x=scaled[g]
        t=sum(x[i] for i in sel)
        a,b=4*t,3*(sum(x)-t)
        d=(a>b)-(a<b)
        return d,d*int(max(a,b)>=2*min(a,b)),int(min(a,b)==0)
    def means(sel):
        x=scaled['FBgn0000071']
        a=sum(x[i] for i in sel)
        b=sum(x)-a
        return (a*1_000_000/(unit*3),b*1_000_000/(unit*4),4*a/(3*b))
    def flags(d,t):
        return d[0]*t[0]<0,d[1]*t[1]<0
    K={g:effect(g,good) for g in genes}
    P={g:effect(g,pos) for g in genes}
    write(OUT/'directions.csv','gene_id libraries_ge10 id_direction position_direction id_twofold position_twofold',
          ((g,ge[g],K[g][0],P[g][0],K[g][1],P[g][1]) for g in genes))
    write(OUT/'focal.csv','sample_id count depth cpm',
          [(s,c,d,round(1e6*c/d,9)) for s,c,d in zip(ids,genes['FBgn0000071'],depths)])
    write(OUT/'focal_means.csv','case treated_mean_cpm untreated_mean_cpm ratio',
          [(a,*means(s)) for a,s in [('keyed',good),('false_positional',pos)]])
    sens=[]
    for n in [1,3,4,7]:
        selected=[g for g in genes if ge[g]>=n]
        opp=[g for g in selected if flags(K[g],P[g])[0]]
        big=[g for g in opp if flags(K[g],P[g])[1]]
        sens.append([n,len(selected),len(opp),len(big),sum(K[g][2] or P[g][2] for g in big)])
    assert sens==[[1,8781,7432,232,4],[3,8148,6912,147,0],[4,7920,6732,131,0],[7,7456,6337,85,0]]
    write(OUT/'sensitivity.csv','min_libraries_ge10 retained opposite_direction opposite_both_ge2x strong_with_zero_arm',sens)
    # Freeze each library's layout and the condition x layout table.
    options=[set(t) for t in combinations(range(7),3) if len(set(t)&singles)==1]
    assert len(options)==18 and good in options and pos not in options
    def names(s): return ' '.join(ids[i] for i in sorted(s))
    outcomes=[]
    swapcounts=Counter()
    strongcounts=Counter()
    for sel in options:
        changed=sel^good
        flips=[]; large=[]
        for g in use:
            a,b=flags(K[g],effect(g,sel))
            if a: flips.append(g)
            if b: large.append(g)
        if len(changed)==2:
            swapcounts.update(flips)
            strongcounts.update(large)
            if changed=={1,4}:
                write(EX/'one_exchange.tsv',fields,[(s,b,'treated' if i in sel else 'untreated')
                        for i,(s,b,c) in enumerate(keyed)])
        outcomes.append((len(changed),names(changed),names(sel),len(flips),len(large),means(sel)[2]))
    outcomes.sort()
    write(OUT/'fixed_layout.csv','changed_labels changed_ids treated_ids reversals strong_reversals focal_ratio',outcomes)
    write(OUT/'single_exchange_by_gene.csv','gene_id reversals_of_6 strong_reversals_of_6',
          [(g,swapcounts[g],strongcounts[g]) for g in use])
    assert (len(swapcounts),len(strongcounts))==(6154,4)
    # Smallest set of confirmations that singles out the declared allocation if they all agree.
    def confirms(S):
        return all((o^good)&set(S) for o in options if o!=good)
    for n in range(8):
        confirming_sets=[names(x) for x in combinations(range(7),n) if confirms(x)]
        if confirming_sets: break
    assert n==3 and len(confirming_sets)==2
    write(OUT/'label_checks.csv','size confirming_set',[(n,c) for c in confirming_sets])
    # A three-row loss with both groups still present.
    drop={'treated1','untreated3','untreated4'}
    conf=[r for r in keyed if r[0] not in drop]
    write(EX/'confounded.tsv',fields,conf)
    # Keep wrong biological labels out of every real intake. These are artificial controls.
    keep=[i for i,s in enumerate(ids) if s not in drop]
    write(EX/'confounded_counts.tsv','gene_id '+' '.join(ids[i] for i in keep),
          ((g,*(row[i] for i in keep)) for g,row in genes.items()))
    blinded=['L05','L02','L07','L01','L03','L06','L04']
    write(EX/'neutral_counts.tsv','gene_id '+' '.join(blinded),((g,*v) for g,v in genes.items()))
    for tag in ['keyed','one_exchange']:
        rows=read_sheet(EX/(tag+'.tsv'))
        write(EX/('neutral_'+tag+'.tsv'),fields,[(v,b,c) for v,(_,b,c) in zip(blinded,rows)])
    write(OUT/'neutral_crosswalk.csv','original_id neutral_id',zip(ids,blinded))
    designs()
    print("Pasilla: 6,912/8,148 opposite, 147 strong. Six single exchanges: 6,154 ever opposite, 4 ever strong.")
    print("Verified 18 fixed-layout assignments and two minimum confirmation sets; see results/.")

def designs():
    groups=('D5','F7','M8')
    tab=[]
    split=read_sheet(EX/'split.csv')
    extra={'new_abc':[('N1',1)],'new_double':[('N1',2)],'two_new':[('N1',1),('N2',1)]}
    for name,allocation in extra.items():
        rows=split+[(f'{b}_{j}_{g}',b,g) for b,n in allocation for j in range(n) for g in groups]
        write(EX/(name+'.csv'),'sample_id batch condition',rows)
    for nm in ['balanced','split','add_1','add_2','add_3','with_reference',*extra,'keyed','confounded']:
        data=read_sheet(EX/(nm+'.tsv' if nm in ('keyed','confounded') else nm+'.csv'))
        pairs=[('treated','untreated')] if nm in ('keyed','confounded') else combinations(groups,2)
        for left,right in pairs:
            z=inspect(data,left,right)
            def lost(t):
                return not {left,right}<={r[2] for r in t} or not inspect(t,left,right)['estimable']
            crit=[r[0] for i,r in enumerate(data) if z['estimable'] and lost(data[:i]+data[i+1:])]
            batches=sorted({r[1] for r in data})
            broken=[b for b in batches if z['estimable'] and lost([r for r in data if r[1]!=b])]
            # Independent dual check, enumerating group partitions including any D6.
            other=sorted({r[2] for r in data}-{left,right})
            cuts=[]
            for k in range(len(other)+1):
                for inc in combinations(other,k):
                    side={left,*inc}
                    costs=[]
                    for b in batches:
                        counts=Counter(g in side for _,v,g in data if v==b)
                        costs.append(min(counts[True],counts[False]))
                    cuts.append((sum(costs),sum(c>0 for c in costs)))
            assert min(x for x,y in cuts)==z['minimum_row_losses']
            assert bool(crit)==(z['minimum_row_losses']==1)
            batch_min=min(y for x,y in cuts)
            assert bool(broken)==(batch_min==1)
            assert lost([r for r in data if r[0] not in z['one_minimum_cut']])
            tab.append([nm,len(data),left,right,z['additive_rank'],z['columns_after_reference_coding'],
                        int(z['estimable']),z['minimum_row_losses'],batch_min,' '.join(crit),' '.join(broken),
                        ' '.join(z['one_minimum_cut'])])
    write(OUT/'design.csv','layout n left right rank columns estimable min_row_loss min_batch_loss critical_rows critical_batches example_row_cut',tab)

if __name__=='__main__': replay()
