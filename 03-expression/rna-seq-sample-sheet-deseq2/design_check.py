"""Design-only check for a two-factor additive model. Python 3.10+, no dependencies."""
import argparse, csv, json, sys
from check_sheet import sheet
from collections import defaultdict, Counter, deque

def inspect(rows, left, right):
    """Each row = (sample ID, batch, condition). Rows are unit edges, even for technical replicates."""
    if not rows or left==right: raise ValueError("need observations and two different conditions")
    seen=set(); graph=defaultdict(Counter)
    for row in rows:
        if len(row)!=3 or any(not isinstance(x,str) or not x or x!=x.strip() for x in row):
            raise ValueError("missing or noncanonical sample_id, batch or condition")
        s,b,c=row
        if s in seen: raise ValueError("repeated sample_id: "+s)
        seen.add(s)
        graph['b',b]['c',c]+=1
        graph['c',c]['b',b]+=1
    u,v=('c',left),('c',right)
    if u not in graph or v not in graph: raise ValueError("missing requested condition")
    # Number of components gives rank in the full, uncentered incidence coding.
    unseen=set(graph); components=0
    while unseen:
        components+=1; stack=[unseen.pop()]
        while stack:
            for y in graph[stack.pop()]:
                if y in unseen: unseen.remove(y);stack.append(y)
    # Integer max-flow/min-cut. The two opposite arcs encode an undirected capacity.
    residual={x:dict(neighbors) for x,neighbors in graph.items()};flow=0
    while True:
        prev={u:None};q=deque([u])
        while q and v not in prev:
            x=q.popleft()
            for y,w in residual[x].items():
                if w and y not in prev: prev[y]=x;q.append(y)
        if v not in prev: break
        z=v; delta=len(rows)
        while z!=u:
            delta=min(delta,residual[prev[z]][z]);z=prev[z]
        z=v
        while z!=u:
            residual[prev[z]][z]-=delta;residual[z][prev[z]]+=delta;z=prev[z]
        flow+=delta
    cut=sorted(s for s,b,c in rows if (('b',b) in prev)!=(('c',c) in prev))
    assert len(cut)==flow
    return dict(contrast=[left,right],n=len(rows),additive_rank=len(graph)-components,
                columns_after_reference_coding=len(graph)-1,components=components,
                estimable=flow>0,minimum_row_losses=flow,one_minimum_cut=cut)

def read_sheet(path):
    data=sheet(path, 'sample_id', ('batch','condition'))
    return [(s,r['batch'],r['condition']) for s,r in data.items()]

def report(rows,left,right):
    result=inspect(rows,left,right)
    sessions=sorted({b for s,b,c in rows})
    def lost(remaining):
        return not {left,right}<={r[2] for r in remaining} or not inspect(remaining,left,right)['estimable']
    # Any critical row is a singleton minimum cut.
    result['critical_single_rows']=[r[0] for i,r in enumerate(rows)
         if result['minimum_row_losses']==1 and lost(rows[:i]+rows[i+1:])]
    result['critical_single_batches']=[b for b in sessions
         if result['estimable'] and lost([r for r in rows if r[1]!=b])]
    if len({r[2] for r in rows})==2:
        detail=[]
        for b in sessions:
            L=[s for s,v,c in rows if v==b and c==left]
            R=[s for s,v,c in rows if v==b and c==right]
            options=[x for x in (L,R) if len(x)==min(len(L),len(R))]
            detail.append(dict(batch=b,minimum=len(options[0]),choices=options))
        if sum(q['minimum'] for q in detail)!=result['minimum_row_losses']:
            raise ArithmeticError('Inconsistent cuts')
        result['binary_confirmation_if_independent_margins_known']={
            'rule':'Choose one list per batch. Requires trusted layouts and within-batch counts. Every checked label must agree.',
            'choices_by_batch':detail}
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description='Condition contrast in a fixed additive batch + condition model. IDs remain local.')
    p.add_argument('sheet');p.add_argument('left');p.add_argument('right')
    args=p.parse_args()
    try: print(json.dumps(report(read_sheet(args.sheet),args.left,args.right),indent=2))
    except (ValueError,OSError,csv.Error,EOFError) as e:sys.exit(str(e))
