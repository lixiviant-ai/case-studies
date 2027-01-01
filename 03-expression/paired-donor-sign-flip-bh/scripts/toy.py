"""A constructed ten-gene example, using signed differences and ordinary BH.
The numbers are not counts or a request body. Only the Python standard library is used.
"""
from itertools import product
from fractions import Fraction as F
import csv
from pathlib import Path
import argparse
from bh_margin import audit

patterns={'A':(1,)*8, 'B':(2,)*8, 'C':(3,)*8, 'D':(2,)*7+(-1,)}
for i,g in enumerate('EFGHIJ',start=1):
    patterns[g]=(i,-i)*4


def paired(d):
    obs=abs(sum(d))
    return F(sum(abs(sum(s*v for s,v in zip(signs,d)))>=obs
                 for signs in product((-1,1),repeat=len(d))),2**len(d))


def demo(out=None):
    if out:
        out.mkdir(parents=True,exist_ok=True)
    coefs=[]
    for gene,d in patterns.items():
        coefs.append([gene,*d])
    if out:
        with (out/'toy_differences.csv').open('w',encoding='utf-8',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows([['gene',*[f'd{i}' for i in range(1,9)]],*coefs])
    for case,j,expected in [('eight',None,4),('omit_1',0,0),('omit_8',7,4)]:
        ps={gene:paired(d if j is None else d[:j]+d[j+1:]) for gene,d in patterns.items()}
        k,report=audit(ps.values())
        assert k==expected and sum(p<=F(1,20) for p in ps.values())==4
        data={F(r['p']):r for r in report}
        print(case,'A to C',ps['A'],'D',ps['D'],'E to J',ps['E'],'BH calls',k)
        if out:
            with (out/('toy_'+case+'.csv')).open('w',encoding='utf-8',newline='') as f:
                w=csv.writer(f,lineterminator='\n')
                w.writerow(['gene','p','adjusted_fraction','BH_call'])
                for g,p in ps.items():
                    w.writerow([g,str(p),data[p]['adjusted_fraction'],data[p]['rejected_by_BH']])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path)
    demo(parser.parse_args().out)
