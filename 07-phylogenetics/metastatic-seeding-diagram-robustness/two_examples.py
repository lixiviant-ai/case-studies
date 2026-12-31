"""Independent, small reference comparison for two published, lettered trees only.
Uses just the tip sites and named groups in source/two_trees.json. No API or private code.
Counts of distinct labelled trees are not estimates of probability.
"""
from itertools import permutations,product
from collections import Counter
from pathlib import Path
import json,csv
from check_counts import read, check, write

ROOT=Path(__file__).resolve().parent

def three(a,b,c):
    return [(a,(b,c)), (b,(a,c)), (c,(a,b))]

def four(a,b,c,d):
    # Three ways to form two pairs, plus four choices of a singleton with a remaining triple.
    out=[((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]
    group=[a,b,c,d]
    for i,x in enumerate(group):
        out.extend((x,rest) for rest in three(*(group[:i]+group[i+1:])))
    return out

def trees(clone):
    if clone=='m5k_lg70':
        inner=(('B','F'),(('C','I'),'E'),'A','G')
        yield 'fixed',(inner,'D','H')
        for part in four(*inner):
            for t in three(part,'D','H'):
                yield 'refined',t
    elif clone=='m5k_lg95':
        s=('E','F','H')
        r=((('D','K'),'B'),(('G','L'),'I'),'J')
        yield 'fixed',((s,'A','C'),r)
        for e in three(*s):
            for left,right in product(three(e,'A','C'),three(*r)):
                yield 'refined',(left,right)
    else:
        raise ValueError('Only the two stated examples are defined.')

def shape(tree, example, mode):
    names=example['site_by_tip']
    groups=set()
    def descendants(t):
        if isinstance(t,str):
            return t
        check(len(t)==2 or mode=='fixed','binary split')
        below=''.join(sorted(''.join(descendants(x) for x in t)))
        groups.add(below)
        return below
    check(descendants(tree)==''.join(sorted(names)),'one occurrence per tip')
    required={''.join(sorted(c)) for c in example['groups']}|{''.join(sorted(names))}
    check((groups==required if mode=='fixed' else required<=groups),'group preservation')
    return tuple(sorted(groups))

def counts(tree,example):
    tips=example['site_by_tip']
    order=list(tips)
    edges=[]
    def add(t):
        if isinstance(t,str):
            return order.index(t)
        children=[add(x) for x in t]
        index=len(order)
        order.append(None)
        edges.extend((index,x) for x in children)
        return index
    add(tree)
    sites=sorted(set(tips.values()))
    fixed=list(tips.values())
    # One unit per change along a parent-to-child branch. Both examples have sampled LL.
    for labels in product(sites,repeat=len(order)-len(fixed)-1):
        v=fixed+list(labels)+[example['primary']]
        yield [(v[a],v[b]) for a,b in edges if v[a]!=v[b]]

def main():
    examples=json.loads((ROOT/'source/two_trees.json').read_text(encoding='utf-8'))
    source={r['clone']:r for r in read()}
    summaries=[]; checks=[]; directions=[]; pairs=[]; cases=[]
    for e in examples:
        name=e['clone']
        r=source[name]
        sites=set(e['site_by_tip'].values())
        check(e['primary']=='LL' and r['primary_sampled']=='yes' and sites==set(r['sites'].split()),name)
        check(not r['unassessed_0'] and not r['unassessed_1'],name)
        seen=set()
        cost_counts={'fixed':Counter(),'refined':Counter()}
        joint={}
        flags={}
        examples_by_pair={}
        for mode,tree in trees(name):
            identity=shape(tree,e,mode)
            check(identity not in seen,'unique topology')
            seen.add(identity)
            for moves in counts(tree,e):
                n=len(moves)
                cost_counts[mode][n]+=1
                if mode=='fixed':
                    continue
                present=frozenset(moves)
                pattern=(('LL','M') in present,('LL','RL') in present)
                if n<joint.get(pattern,100):
                    joint[pattern]=n
                    examples_by_pair[pattern]=Counter(moves)
                if n<=r['refined_min']+1:
                    flags.setdefault(n,set()).add(present)
        n_binary=len(seen)-1
        check(n_binary=={'m5k_lg70':45,'m5k_lg95':27}[name],name)
        fixed,ref=cost_counts['fixed'],cost_counts['refined']
        k=min(ref)
        check(k==r['refined_min'] and min(fixed)==r['fixed_tree_min'] and fixed[min(fixed)]==r['fixed_best_labels'],name)
        check(sum(ref.values())==n_binary*len(sites)**(len(e['site_by_tip'])-2),'complete label set')
        checks.append(dict(clone=name,groups_as_tips=len(e['site_by_tip']),fixed_min=min(fixed),
            best_fixed_labelings=fixed[min(fixed)],binary_trees=n_binary,refined_min=k,
            refined_labelings_at_min=ref[k],refined_labelings_exactly_one_above=ref[k+1]))
        for delta in (0,1):
            admitted=set().union(*(fs for cost,fs in flags.items() if cost<=k+delta))
            must=set.intersection(*(set(x) for x in admitted))
            can=set().union(*admitted)
            all_pairs=set(permutations(sites,2))
            status={a:('required' if a in must else 'optional' if a in can else 'excluded') for a in all_pairs}
            totals=Counter(status.values())
            for word in ['required','optional','excluded']:
                check(totals[word]==r[word+'_'+str(delta)],(name,word,delta))
            for a,b in sorted(status):
                directions.append(dict(clone=name,maximum_cost=k+delta,origin=a,destination=b,classification=status[a,b]))
            summaries.append(dict(clone=name,maximum_cost=k+delta,required=totals['required'],
                    optional=totals['optional'],excluded=totals['excluded']))
        expected={(True,True):6,(True,False):7,(False,True):7,(False,False):8} if name=='m5k_lg70' else {(True,True):5,(True,False):7,(False,True):7}
        check(joint==expected,(name,'joint minimum'))
        for m,rl in [(True,True),(True,False),(False,True),(False,False)]:
            cost=joint.get((m,rl))
            pairs.append(dict(clone=name,LL_to_M='yes' if m else 'no',LL_to_RL='yes' if rl else 'no',
                 least_cost=cost if cost is not None else 'infeasible',within_minimum_plus_one='yes' if cost is not None and cost<=k+1 else 'no'))
            if name=='m5k_lg70':
                example=examples_by_pair[m,rl]
                cases.append(dict(LL_to_M='yes' if m else 'no',LL_to_RL='yes' if rl else 'no',
                    changes=sum(example.values()),one_example=' | '.join(f'{a} to {b} x{n}' for (a,b),n in sorted(example.items()))))
        print(name,'matches the fixed baseline and both published marginal totals. Joint minima (both, M alone, RL alone, neither):',
              [p['least_cost'] for p in pairs[-4:]])
    write('two_tree_check',checks)
    write('two_tree_counts',summaries)
    write('two_tree_directions',directions)
    write('two_tree_joint',pairs)
    write('lg70_example_movements',cases)

if __name__=='__main__':
    main()
