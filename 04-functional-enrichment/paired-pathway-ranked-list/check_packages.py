"""Check three independent routes. Package versions are pinned in requirements.txt."""
import csv
from importlib.metadata import version
import math
from pathlib import Path
import sys

import gseapy as gp
import numpy as np
import scipy.stats as stats
from build_distinct import make
import exact as e

def paired_tail(x):
    res=stats.permutation_test((np.asarray(x,dtype=np.int64),), np.sum,
            permutation_type="samples",alternative="two-sided",n_resamples=np.inf)
    e.check(len(res.null_distribution)==256 and res.pvalue==e.tail(x)/256,"SciPy tail")
    return int(res.pvalue*256)

def run(write):
    for line in (e.ROOT/'requirements.txt').read_text().splitlines():
        name,num=line.split("==")
        e.check(version(name)==num,f"Use {name} {num} for this package check")
    e.evaluate()
    # Same SciPy computation on raw and row-normalized sums at every placement.
    for ix in e.combinations(range(8),3):
        b=tuple(-1 if i in ix else 2 for i in range(8))
        paired_tail(e.totals(e.A,b)); paired_tail(e.totals(e.A,b,13,14))
    paired_tail(e.A); paired_tail(e.B)
    regenerated=make()
    rows=[['panel','study','term','ES','NES','nominal_p_as_printed','permutations','seed']]
    engine=[['study','signs_S1_to_S8','absolute_ES_engine','absolute_ES_integer_walk','inclusive_tail_integer']]
    for name in ('original','distinct'):
        distinct=name=='distinct'
        sets=e.sets(distinct)
        ref=None
        for study in e.LABELS:
            data=e.DATA/f'{name}_{study}.tsv'
            if distinct:
                matrix=e.load_matrix(data)
                e.check(np.array_equal(regenerated[study],np.array(list(matrix.values()))),"regenerated matrix")
                t=e.scoremap(matrix,e.S[0])
                rnk=e.rankfile(t,lambda val:e.decimal_string(val,9))
                samples=np.stack(list(matrix.values())).astype(np.int64)
                signs=np.array(e.S,dtype=np.int64)
                q=stats.ttest_1samp(signs[:,None,:]*samples, popmean=0, axis=-1).statistic
                for idx,s in enumerate(e.S):
                    values=e.scoremap(matrix,s)
                    ordered=sorted(values,key=values.get,reverse=True)
                    expected=e.score_es(values,sets['TARGET'])
                    e.check(np.max(np.abs(np.array(list(values.values()))/1e9-q[idx]))<5.01e-10,"t-stat mismatch")
                    # Active engine underlying gseapy.prerank in 1.3.2, with zero
                    # internal permutations. Only its raw ES magnitude is used.
                    out=gp.gse.prerank_rs(ordered,[values[g]/1e9 for g in ordered],sets,1.0,15,500,0,1,731)
                    result=next(x for x in out.summaries if x.term=='TARGET')
                    e.check(abs(abs(result.es)-float(abs(expected)))<1e-12,"GSEApy ES magnitude mismatch")
                    engine.append([study,''.join('+' if z>0 else '-' for z in s),
                            f'{abs(result.es):.12f}',str(abs(expected)),int(abs(expected)>=e.F(13,14))])
            else:
                with data.open() as f:
                    raw=list(csv.reader(f,delimiter='\t'))[1:]
                scores={k:sum(map(float,v)) for k,*v in raw}
                rnk=e.rankfile(scores,str)
            e.check(rnk.encode()==(e.DATA/f'{name}.rnk').read_bytes(),"file differs")
            # Feed GSEApy the actual .rnk and .gmt files from the companion.
            gpout=gp.prerank(rnk=str(e.DATA/(name+'.rnk')),gene_sets=str(e.DATA/(name+'.gmt')),
                    min_size=15,max_size=500,threads=1,seed=731,permutation_num=10000,weight=1.,
                    ascending=False,no_plot=True,outdir=None,method='permutation')
            got=gpout.res2d.set_index('Term')
            e.check(set(got.index)==set(sets),'gene sets changed')
            both=[]
            for term in sets:
                vals=tuple(float(got.loc[term,k]) for k in ('ES','NES','NOM p-val'))
                both.append(vals)
                rows.append([name,study,term,*[f'{v:.12g}' for v in vals],10000,731])
            if ref is None:
                ref=both
            e.check(both==ref,'GSEApy mismatch between studies')
            e.check(abs(both[0][0]-(13/14 if distinct else 25/42))<1e-12,'ES')
            if not distinct:
                e.check(abs(both[0][1]-1.8831260356308164)<1e-11,'NES')
            print(name,study,both[0])
    e.emit(e.OUT/'gseapy.csv',e.table(rows),write)
    e.emit(e.OUT/'engine_by_sign.csv',e.table(engine),write)
    print('PASS. Regenerated both distinct matrices. SciPy confirms 114 sum tests and 51,200 t statistics.')
    print('Four GSEApy file runs. All 512 ES magnitudes agree within 1e-12. Exact counts use integer comparisons.')

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--write',action='store_true',help='regenerate the two package result tables in this copy')
    run(p.parse_args().write)
