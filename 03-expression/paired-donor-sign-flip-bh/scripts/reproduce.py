"""Rebuild the downstream case study, independently of the earlier 4-study archive.
Reads published aggregate counts from a local folder or fetches the four files on request.
No outbound requests unless --download is selected. Does not submit an API job.
"""
from pathlib import Path
import argparse
import csv
from fractions import Fraction as F
import hashlib
import itertools
import math
import platform
import urllib.request
import numpy as np
import scipy
from scipy.stats import permutation_test, false_discovery_control
import statsmodels
from statsmodels.stats.multitest import multipletests
from bh_margin import audit

ROOT = Path(__file__).resolve().parents[1]
COMMIT = '61497b3f1d1135611f0cc9576b4fdbd479671489'
URL = ('https://raw.githubusercontent.com/lixiviant-ai/case-studies/' + COMMIT +
       '/03-expression/scrna-pseudobulk-label-double-dipping/results/')
FILES = {
    'full': ('pseudobulk_baseline.csv', 'd12922ba8ef0a933cb6f3ac6be019c0ebc69f1e0e93651299e516454db3f0969'),
    'jun61': ('pseudobulk_reassigned_jun_2pct.csv', 'f2eb9fb644bc171e80114a3935e9eba3105917007ede6f3bbdfcdcd957be1702'),
    'cx74': ('pseudobulk_reassigned.csv', '3807d113c694dbff2195674870292fbaa9e7eec22a5135ab9f20dbe1d7027505'),
    'cx177': ('pseudobulk_reassigned_cxcl16_5pct.csv', '7082f10bfbcb8f457563efeca832d64916ae9d22aa1c0d275b4e73b0f659899c')
}
M = 10029
MARKERS = ('ISG15','IFIT1','MX1','STAT1','C1QB','JUN','CXCL16','TMEM176B','MYL6','TMSB4X','RIN1')


def load(folder, label, download):
    name, digest = FILES[label]
    path = folder/name
    if not path.exists() and download:
        folder.mkdir(exist_ok=True, parents=True)
        with urllib.request.urlopen(URL+name, timeout=60) as response:
            raw = response.read()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError('Unexpected input bytes for '+name)
        path.write_bytes(raw)
    if not path.exists():
        raise FileNotFoundError(f'{path} missing. Supply the pinned files or use --download.')
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Wrong SHA-256 for {name}. Expected {digest}.')
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader = csv.reader(f)
        genes = next(reader)[1:]
        rows = list(reader)
    samples = [r[0] for r in rows]
    x = np.array([[int(n) for n in row[1:]] for row in rows], dtype=np.int64)
    assert x.shape == (16, M) and len(set(genes)) == len(genes) == M
    assert len(set(samples)) == 16 and np.all(x>=0)
    for a,b in zip(samples[::2],samples[1::2]):
        assert a.endswith('_ctrl') and b == a[:-5]+'_stim'
    if label == 'full':
        assert np.all(x.sum(0)>=10) and np.all((x>0).sum(0)>=3)
    return x, genes, samples


def factors(x):
    cols = np.all(x>0, axis=0)
    values = np.log(x[:,cols].astype(float))
    s = np.exp(np.median(values-values.mean(0), axis=1))
    assert np.all(np.isfinite(s)) and np.all(s>0)
    return s, int(cols.sum())


def save(folder, label, rows):
    with (folder/(label+'.csv')).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def sci(d):
    return permutation_test((d,), np.sum, axis=0, permutation_type='samples',
                            n_resamples=np.inf, batch=16, alternative='two-sided').pvalue


def compute(x, s, label, genes, tiers, markers):
    z = np.log2(1+x/s[:,None])
    d = z[1::2]-z[::2]
    n = len(d)
    N = 2**n
    # Reversal pairs give equal absolute sums. Fix the first sign positive.
    di = np.rint(1e9*d).astype(np.int64)
    assert np.abs(di).max() < 2**48
    half = np.array(list(itertools.product((-1,1),repeat=n-1)), dtype=np.int64)
    tail = 2*(np.abs(di[0]+half@di[1:])>=np.abs(di.sum(0))).sum(0)
    all_signs = np.array(list(itertools.product((-1.,1.),repeat=n)))
    floattail = (np.abs(all_signs@d)>=np.abs(d.sum(0))-1e-11).sum(0)
    np.testing.assert_array_equal(tail, floattail)
    assert np.all(tail>=2) and np.all(tail%2==0)
    p = tail/N
    np.testing.assert_array_equal(sci(di),p)
    # Verify ordinary BH three ways, matching by gene, not only by total.
    cut, report = audit(F(int(t),N) for t in tail)
    lookup = {int(F(r['p'])*N): r for r in report}
    q = np.array([float(F(lookup[t]['adjusted_fraction'])) for t in tail])
    hit = np.array([bool(lookup[t]['rejected_by_BH']) for t in tail])
    assert hit.sum()==cut
    i = np.arange(1,M+1)
    k = max(i[np.sort(tail)*20*M<=N*i], default=0)
    assert cut==k
    sm,smq,_,_ = multipletests(p, alpha=.05, method='fdr_bh')
    for vals in [false_discovery_control(p,method='bh'),smq]:
        np.testing.assert_allclose(vals,q,rtol=1e-13,atol=1e-15)
        np.testing.assert_array_equal(vals<=.05,hit)
    np.testing.assert_array_equal(sm,hit)
    assert np.array_equal((d>0).all(0)|(d<0).all(0),tail==2)
    if label=='full' or n==7:
        direct = sci(d)
        ix = np.flatnonzero(direct!=p)
        if len(ix):
            print('Native float SciPy tail differences',label,[(genes[i],float(direct[i]),float(p[i])) for i in ix])
        np.testing.assert_array_equal(false_discovery_control(direct)<=.05, hit)
    tiers.extend(dict(run=label, **r) for r in report)
    for gene in MARKERS:
        j = genes.index(gene)
        vals=d[:,j]
        markers.append(dict(run=label,gene=gene,positive=int(sum(vals>0)),zero=int(sum(vals==0)),
            negative=int(sum(vals<0)),mean_delta=f'{vals.mean():.10f}',median_delta=f'{np.median(vals):.10f}',
            p=str(F(int(tail[j]),N)),bh_adjusted=f'{q[j]:.12f}',called=int(hit[j])))
        if gene in MARKERS[:4] and (label=='full' or n==7):
            assert np.all(vals>0) and tail[j]==2
    return dict(tail=tail, p=p, q=q, hit=hit, d=d, sign=np.sign(d.sum(0)).astype(int))


def main():
    if not __debug__:
        raise RuntimeError('Run without optimization so the checks are active.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,default=ROOT/'cache')
    ap.add_argument('--download',action='store_true')
    ap.add_argument('--out',type=Path,default=ROOT/'replayed')
    args = ap.parse_args()
    out = args.out
    out.mkdir(parents=True,exist_ok=True)
    x, genes, samples = load(args.inputs,'full',args.download)
    s, nr = factors(x)
    assert nr==5017
    runs, tiers, markers, omissions, edits, stable = {}, [], [], [], [], []
    base = runs['full'] = compute(x,s,'full',genes,tiers,markers)
    bh, p0, sign0 = base['hit'],base['p'],base['sign']
    one, two = p0==1/128, p0==1/64
    assert (one.sum(),two.sum(),bh.sum())==(2464,675,3139)
    assert ((base['d'][:,two]==0).any(0)).sum()==126
    assert ((base['d'][:,one]>0).all(0)).sum()==1298
    assert np.all(x[2:4,genes.index('C1QB')]==0)
    def deletion_record(key, arm, j, refs):
        a = runs[key]
        floor = a['tail']==2
        marginal = a['p']<=.05
        grid = 2**len(a['d'])
        need = math.ceil(F(40*M,grid))
        assert np.all(a['sign'][bh]==sign0[bh])
        omissions.append(dict(run=key,normalization=arm,omit=j,pairs=len(a['d']),
           reference_genes=refs,assignments=grid,family=M,p_min=str(F(2,grid)),
           at_min=floor.sum(),needed_at_min=need,margin_at_min=int(floor.sum())-need,
           from_first=(floor&one).sum(),from_second=(floor&two).sum(),from_others=(floor&~bh).sum(),
           le_1_64=(a['p']<=1/64).sum(),raw_le_005=marginal.sum(),BH_calls=a['hit'].sum(),
           original_raw_le_005=(marginal&bh).sum(),original_max_raw=str(F(float(a['p'][bh].max()))),
           original_same_sum_sign=(bh&(a['sign']==sign0)).sum(),min_adjusted=f"{a['q'].min():.12f}"))
    deletion_record('full','full',0,nr)
    refiltered, flags = [], []
    for j in range(8):
        y = np.delete(x,[2*j,2*j+1],0)
        refitted,new_nr = factors(y)
        for arm,sf,num in [('fixed',np.delete(s,[2*j,2*j+1]),nr),('refit',refitted,new_nr)]:
            key = arm+str(j+1)
            a = runs[key] = compute(y,sf,key,genes,tiers,markers)
            deletion_record(key,arm,j+1,num)
            assert not a['hit'].any()
            if arm=='fixed':
                assert np.all(a['p']<=2*p0) and np.all(a['q']<=2*base['q']+1e-13)
                assert np.all(a['sign'][p0<.5]==sign0[p0<.5])
        # A monotone filter cannot rescue a gene excluded in the 16-sample table.
        # Every gene used to estimate refitted size factors has 14 positive counts.
        eligible=(y.sum(0)>=10)&((y>0).sum(0)>=3)
        flags.append(eligible)
        s2,r2=factors(y[:,eligible])
        assert r2==new_nr
        np.testing.assert_allclose(s2,refitted,rtol=1e-13,atol=1e-15)
        psub=runs['refit'+str(j+1)]['p'][eligible]
        msub=len(psub)
        cut,group=audit(F(float(v)) for v in psub)
        adj=false_discovery_control(psub,method='bh')
        decision,smq,_,_=multipletests(psub,alpha=.05,method='fdr_bh')
        assert cut==int(sum(adj<=.05))==int(sum(decision))==0
        np.testing.assert_allclose(adj,smq,rtol=1e-13,atol=1e-15)
        assert group[0]['p']=='1/64' and abs(float(F(group[0]['adjusted_fraction']))-min(adj))<1e-13
        refiltered.append(dict(omit=j+1,eligible=msub,removed=M-msub,original_calls_filtered=int(sum(bh&~eligible)),
            at_1_64=group[0]['cumulative'],need=group[0]['required'],margin=group[0]['margin'],
            min_adjusted=f'{min(adj):.12f}',BH_calls=cut))
    for arm in ['fixed','refit']:
        subset = [runs[arm+str(i)] for i in range(1,9)]
        raw = np.array([a['p'] for a in subset])
        all_floor=(raw==1/64).all(0)
        common=(raw<=.05).all(0)
        if arm=='fixed':
            assert np.all((raw[:,two]==1/64).sum(0)==1)
        stable.append(dict(normalization=arm,per_run_min=int((raw[:,bh]<=.05).sum(1).min()),
            per_run_max=int((raw[:,bh]<=.05).sum(1).max()),all_eight_raw=int((bh&common).sum()),
            all_eight_first_group_still_at_min=int((one&all_floor).sum()),
            all_eight_keep_direction=int((bh&np.array([a['sign']==sign0 for a in subset]).all(0)).sum()),
            failures_over_eight_runs=int((raw[:,bh]>.05).sum()),distinct_original_failures=int((bh&~common).sum())))
    assert [r['all_eight_raw'] for r in stable]==[3139,3129]
    assert [r['all_eight_first_group_still_at_min'] for r in stable]==[2464,2420]
    # Fixed family diagnostics. These are arithmetic controls, not new study designs.
    controls=[]
    for name,raw in [('full',p0),('round_up_1_64',np.ceil(64*p0)/64),
                     ('append_15',np.r_[p0,np.ones(15)]),('append_16',np.r_[p0,np.ones(16)])]:
        count, group=audit(F(float(v)) for v in raw)
        assert count==(false_discovery_control(raw)<=.05).sum()
        if name=='round_up_1_64':
            np.testing.assert_array_equal(false_discovery_control(raw)<=.05,bh)
        r=next(r for r in group if r['p']=='1/64')
        controls.append(dict(scenario=name,m=len(raw),le_1_64=r['cumulative'],need=r['required'],
                             margin=r['margin'],BH_calls=count))
    assert [r['BH_calls'] for r in controls]==[3139,3139,3139,2464]
    for name in FILES:
        if name=='full':
            continue
        y,yn,ys = load(args.inputs,name,args.download)
        assert genes==yn and samples==ys
        same=(x==y).all(0)
        if name=='jun61':
            same_jun=same
        for arm,sf in [('fixed',s),('refit',factors(y)[0])]:
            key=name+'_'+arm
            a = runs[key] = compute(y,sf,key,genes,tiers,markers)
            call,raw=a['hit'],a['p']
            lose=bh&~call
            gain=~bh&call
            unchanged=lose&same&(p0==raw)
            assert np.all(raw[unchanged]==1/64)
            edits.append(dict(run=key,at_min=(raw==1/128).sum(),le_1_64=(raw<=1/64).sum(),
                leave_1_64=(bh&(raw>1/64)).sum(),enter_1_64=(~bh&(raw<=1/64)).sum(),
                BH_calls=call.sum(),lost=lose.sum(),gained=gain.sum(),lost_same_raw=(lose&(raw==p0)).sum(),
                lost_same_raw_and_counts=unchanged.sum(),same_counts=same.sum(),
                adjusted_at_1_64=f"{a['q'][raw==1/64][0]:.12f}"))
            if key=='jun61_refit':
                assert (lose.sum(),gain.sum(),unchanged.sum())==(682,10,196)
                assert unchanged[genes.index('C1QB')]
                assert not (unchanged & (a['d']==base['d']).all(0)).any()
                names=[dict(gene=genes[i],p='1/64',baseline_bh=f"{base['q'][i]:.12f}",
                            refit_bh=f"{a['q'][i]:.12f}") for i in np.flatnonzero(unchanged)]
    # A compact per-gene audit table. Each run column is the full two-sided tail count.
    details=[dict(gene=g,p=str(F(float(p0[j]))),full_direction=sign0[j],
                  jun61_same_16_counts=int(same_jun[j]),
                  refilter_mask='b'+''.join(str(int(v[j])) for v in flags),
                  **{k:int(a['tail'][j]) for k,a in runs.items()})
             for j,g in enumerate(genes)]
    for name,data in [('omissions',omissions),('tiers',tiers),('markers',markers),
                     ('retention',stable),('refiltered',refiltered),('controls',controls),('reassignments',edits),
                     ('unchanged_losses',names),('gene_tails',details)]:
        save(out,name,data)
    print('All checks passed.',len(runs),'matrices or analysis settings,',len(runs)*M,
          'matched gene decisions, including',17*M,'in full and omission runs.')
    print('Refiltering separately gave zero calls across',sum(r['eligible'] for r in refiltered),'eligible comparisons.')
    print('Python',platform.python_version(),'NumPy',np.__version__,'SciPy',scipy.__version__,
          'statsmodels',statsmodels.__version__)


if __name__=='__main__':
    main()
