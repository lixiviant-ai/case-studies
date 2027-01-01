"""Construct a synthetic, balanced second example. NumPy 2.3.5, PCG64."""
from pathlib import Path
import csv
import numpy as np

def make():
    rng = np.random.Generator(np.random.PCG64(731))
    def group(row):
        jitter=rng.integers(-200,201,(4,8),dtype=np.int64)
        return 1000*np.array(row)+np.vstack((jitter,-jitter))
    a = group([2]*6+[-1]*2)
    b = group([2]*5+[-1]*3)
    rest = rng.integers(-3000,3001,(84,8),dtype=np.int64)
    return {'overlap':np.vstack((a,b,rest)), 'apart':np.vstack((a,b[:,::-1],rest))}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('destination',type=Path,help='a fresh output directory')
    dst=p.parse_args().destination
    dst.mkdir(parents=True,exist_ok=False)
    for label,arr in make().items():
        with (dst/f'distinct_{label}.tsv').open('w',newline='',encoding='utf8') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(['gene']+[f'S{i+1}' for i in range(8)])
            w.writerows([f'G{i:02d}',*row] for i,row in enumerate(arr))
