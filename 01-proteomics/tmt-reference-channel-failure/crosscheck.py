"""Independent arithmetic check for the teaching-file replay, Python 3.10+.
Requires numpy and pandas. Decode the same pinned object through a separate
column scan, then recompute ratios via products and logs of channel totals.
"""
import argparse, gzip, hashlib, math, re, struct
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
def need(b,message):
    if not b:
        raise ValueError(message)

def check(file,folder):
    data=file.read_bytes()
    need(hashlib.sha256(data).hexdigest()=="3803ec126bb93dc050c81991862817f4de11fec5bb1d5f80c907169367b51e16","unexpected input")
    raw=gzip.decompress(data)
    # Nine text columns, one labelled factor, one numeric vector.
    n=struct.unpack_from(">I",raw,raw.index(b'\x00\x00\x00\x10\x00\x00\x4f\x88')+4)[0]
    prefix=raw[raw.index(b"input.pd")+8:raw.index(b"levels")]
    chars=[v[8:].decode("ascii") for v in re.findall(b'\x00\x04\x00\x09\x00\x00\x00.[\x20-\x7e]+',prefix,flags=re.S)]
    need(len(chars)==n*9,"column scan")
    mat=np.array(chars,dtype=object).reshape(9,n)
    nums=np.frombuffer(raw,dtype=">f8",count=n,offset=raw.index(b"factor\x00\x00\x00\xfe")+18).astype(float)
    labels=np.frombuffer(raw,dtype=">i4",count=n,offset=raw.index(b"\x00\x00\x03\x0d\x00\x00\x4f\x88")+8).astype(int)
    conds=np.array(["0.125","0.5","0.667","1","Norm"])[labels-1]
    need((conds==mat[8]).all(),"different condition labels")
    d=pd.DataFrame(dict(p=mat[0],m=mat[4],run=mat[6],peptide=mat[1],charge=mat[2],channel=mat[7],value=nums,cond=conds))
    need(n==20360 and d.value.isna().sum()==180,"raw flow")
    x=d.pivot(index=["p","m","run","peptide","charge"],columns="channel",values="value").dropna()
    need(x.shape==(1968,10) and (x>0).all().all(),"match filter")
    sums=x.groupby(level=[0,1,2]).sum()
    need(len(sums)==150,"protein x run count")
    annotation=d[["m","cond","channel"]].drop_duplicates()
    # Independent direct calculation of the mean log reference gap.
    gap=np.log2(sums["126"]/sums["131"]).groupby(level=[0,1]).mean().abs()
    saved=pd.read_csv(folder/"plex_summary.csv").set_index(["protein","mixture"])
    need(np.max(np.abs(gap.sort_index().values-saved.abs_log2_ref_gap.sort_index().values))<5.01e-11,"gap mismatch")
    need([int((gap>2*e).sum()) for e in (.01,.02,.025,.03,.05,.1,.15)]==[38,30,26,23,12,3,0],"gap checks")
    need(((gap>.06).groupby(level=0).sum()>1).sum()==7,"gap grouping")
    l={}
    for (p,m),block in sums.groupby(level=[0,1]):
        ab=annotation.loc[(annotation.m==m)&(annotation.cond=="0.5"),"channel"]
        need(len(ab)==2,"condition duplicates")
        # Geometric mean of three linear ratios. The difference in log2
        # is taken only after the ratio of the two plex summaries.
        samples=block[list(ab)].sum(axis=1)
        for drop in ["126","131","full"]:
            refs=block[[k for k in ("126","131") if k!=drop]]
            q=samples/(2*refs.mean(axis=1))
            l[p,m,drop]=math.prod(q)**(1/3)
    rows=pd.read_csv(folder/"known_deletions.csv",dtype={"omit_channel":str})
    need(len(rows)==1000 and rows.endpoint.sum()==400,"deletion count")
    worst=0.
    for row in rows.itertuples():
        p,a,b,m,c=row.protein,row.left,row.right,row.omit_plex,row.omit_channel
        full=math.log2(l[p,a,"full"]/l[p,b,"full"])
        after=math.log2(l[p,a,c if a==m else "full"]/l[p,b,c if b==m else "full"])
        worst=max(worst,abs(full-row.both),abs(after-row.after),abs(after-full-row.change))
        need((after*full<0)==bool(row.strict_sign_flip),"sign")
    need(worst<5.01e-11,"arithmetic discrepancy")
    grouped=rows[rows.endpoint==1].groupby(["protein","left","right"])
    m=grouped.absolute_shift.max()
    need([int((m>t).sum()) for t in (0.025,0.05,0.10,0.20)]==[79,36,11,0],"shift grid")
    flips=grouped.strict_sign_flip.max()
    big=grouped.both.first().abs()>0.1
    need((flips.sum(),big.sum(),flips[big].sum())==(42,29,1),"flip summary")
    flags=rows[rows.absolute_shift>0.10]
    hit=set(zip(flags.protein,flags.omit_plex))
    need(len(flags)==20 and hit=={("Q9UGP8","Mixture1"),("Q9Y450","Mixture2"),("Q9Y450","Mixture3")},"localisation")
    counts=x.groupby(level=[0,1,2]).size().groupby(level=[0,1]).min()
    for minimum,eligible,sensitive in [(1,100,11),(2,93,6),(5,76,0)]:
        ok=m[[min(counts[p,a],counts[p,b])>=minimum for p,a,b in m.index]]
        need(len(ok)==eligible and sum(ok>0.1)==sensitive,"support sensitivity")
    print("PASS. Verified 1,000 single deletions and all baseline contrasts.")
    print("Largest absolute discrepancy vs 10-decimal CSV:",format(worst,".4g"))
    print("Verified 400 endpoint cases and 20 changes above 0.10 in 11 pairs, from 3 protein-plex groups.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"local"/"input.pd.rda")
    p.add_argument("--results",type=Path,default=ROOT/"results")
    a=p.parse_args()
    check(a.source,a.results)
