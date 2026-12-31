"""Rebuild the matched comparison from the public, clone-level count sheet. Standard library only."""
from pathlib import Path
from collections import Counter
import csv

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'tables'
OUT.mkdir(exist_ok=True)

def check(test,label):
    if not test:
        raise ValueError('Check failed: '+str(label))

def write(name,rows):
    with (OUT/(name+'.csv')).open('w',encoding='utf-8',newline='') as h:
        c=csv.DictWriter(h,fieldnames=rows[0].keys(),lineterminator='\n')
        c.writeheader()
        c.writerows(rows)

def read():
    with (ROOT/'source/counts.csv').open(encoding='utf-8',newline='') as f:
        rows=list(csv.DictReader(f))
    check(len(rows)==len({(r['mouse'],r['clone']) for r in rows})==74,'one row per mouse and clone')
    for r in rows:
        for k,v in r.items():
            if k not in ['mouse','clone','sites','primary_sampled','all_features_0','all_features_1']:
                r[k]=int(v)
                check(r[k]>=0,k)
        n=len(set(r['sites'].split()))
        check(r['pairs']==n*(n-1) and r['fixed_best_labels']>=1, r['clone'])
        for suffix in ('_0','_1'):
            check(r['assessed'+suffix]+r['unassessed'+suffix]==r['pairs'],r['clone'])
            check(sum(r[x+suffix] for x in ('required','optional','excluded'))==r['assessed'+suffix],r['clone'])
            check(r['all_features'+suffix]!='yes' or r['unassessed'+suffix]==0,r['clone'])
    return rows

def summarize(label,subset):
    t=lambda key:sum(r[key] for r in subset)
    r0,r1,o0,o1,e0,e1=[t(k) for k in ('required_0','required_1','optional_0','optional_1','excluded_0','excluded_1')]
    return dict(group=label,clones=len(subset),pairs=t('pairs'),required_0=r0,optional_0=o0,excluded_0=e0,
        required_1=r1,optional_1=o1,excluded_1=e1,became_optional_from_required=r0-r1,
        became_optional_from_excluded=e0-e1,clones_with_optional_1=sum(r['optional_1']>0 for r in subset),
        clones_with_both_1=sum(r['optional_1']>0 and r['required_1']>0 for r in subset),
        requirements_in_those_clones_1=sum(r['required_1'] for r in subset if r['optional_1']>0))

def main():
    rows=read()
    full0=[r for r in rows if not r['unassessed_0']]
    full1=[r for r in rows if not r['unassessed_1']]
    paired=[r for r in full0 if not r['unassessed_1']]
    check((len(full0),len(full1),len(paired))==(68,67,67),'coverage')
    check({r['clone'] for r in full0 if r['unassessed_1']}=={'m5k_lg23'},'partial follow-up')
    check(Counter(r['mouse'] for r in paired)=={'5k':55,'100k':12},'cohort')
    coverage=[]
    for i,full in enumerate([full0,full1]):
        coverage.append(dict(extra_moves=i,eligible=len(rows),full_directed_pairs=len(full),
            all_features=sum(r['all_features_'+str(i)]=='yes' for r in rows),
            partial=len(rows)-len(full),all_pairs=sum(r['pairs'] for r in rows),
            assessed_all=sum(r['assessed_'+str(i)] for r in rows),
            pairs_in_fully_assessed_clones=sum(r['pairs'] for r in full)))
    write('coverage',coverage)
    compare=[]
    for unique in (True,False):
        sel=[r for r in full0 if (r['fixed_best_labels']==1)==unique]
        ambiguous=sum(r['optional_0']>0 for r in sel)
        compare.append(dict(optimal_fixed_labelings='one' if unique else 'multiple',clones=len(sel),
            any_optional_at_refined_min=ambiguous,no_optional_at_refined_min=len(sel)-ambiguous))
    check([(r['clones'],r['any_optional_at_refined_min']) for r in compare]==[(21,8),(47,41)],'fixed tree')
    write('fixed_vs_refined',compare)
    losses=[]
    for r in paired:
        lost=r['required_0']-r['required_1']
        opened=r['excluded_0']-r['excluded_1']
        check(min(lost,opened)>=0 and lost+opened==r['optional_1']-r['optional_0'],r['clone'])
        losses.append(dict(mouse=r['mouse'],clone=r['clone'],required_to_required=r['required_1'],
            required_to_optional=lost,optional_to_optional=r['optional_0'],excluded_to_optional=opened,
            excluded_to_excluded=r['excluded_1']))
    write('paired_transitions_by_clone',losses)
    groups=[('all paired',paired)]
    groups += [('mouse '+m,[r for r in paired if r['mouse']==m]) for m in ('5k','100k')]
    groups += [('LL sampled '+ys,[r for r in paired if r['primary_sampled']==ys]) for ys in ('yes','no')]
    groups += [('full feature coverage at both limits',[r for r in paired if r['all_features_0']==r['all_features_1']=='yes'])]
    output=[summarize(k,v) for k,v in groups]
    write('groups',output)
    t=output[0]
    tr=[dict(at_minimum='required',required=t['required_1'],optional=t['became_optional_from_required'],excluded=0),
        dict(at_minimum='optional',required=0,optional=t['optional_0'],excluded=0),
        dict(at_minimum='excluded',required=0,optional=t['became_optional_from_excluded'],excluded=t['excluded_1'])]
    check([list(r.values())[1:] for r in tr]==[[127,103,0],[0,229,0],[0,207,122]],'transition counts')
    check((t['pairs'],t['clones_with_optional_1'],t['clones_with_both_1'],t['requirements_in_those_clones_1'])==(788,66,56,125),'mixed')
    write('transitions',tr)
    by_clone=[]
    for i in ('0','1'):
        for opt,req in [(True,True),(True,False),(False,True),(False,False)]:
            s=[r for r in paired if (r['optional_'+i]>0)==opt and (r['required_'+i]>0)==req]
            by_clone.append(dict(extra_moves=i,any_optional=opt,any_required=req,clones=len(s),requirements=sum(r['required_'+i] for r in s)))
    write('coexistence',by_clone)
    check(sum(r['optional_0']==0 for r in paired)==18 and sum(r['optional_0']==0<r['optional_1'] for r in paired)==17,'new ambiguity')
    check([r['clone'] for r in paired if not r['optional_1']]==['m100k_lg16'],'stable clone')
    change=Counter('all' if r['required_0']==r['required_1'] else ('none' if not r['required_1'] else 'some') for r in paired)
    check(change=={'all':22,'some':35,'none':10} and min(r['required_0'] for r in paired)>0,'retention')
    write('retention',[dict(initial_requirements_kept=k,clones=change[k]) for k in ['all','some','none']])
    print('Matched 67 clones, 788 directed pairs. Of 230 required, 127 remained required and 103 became optional.')
    print('56 of 66 clones with optional arrows at the wider limit retained 125 required arrows in total.')

if __name__=='__main__':
    main()
