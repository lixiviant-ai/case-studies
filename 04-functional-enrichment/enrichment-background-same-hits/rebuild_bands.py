"""Rebuild the derived abundance strata and check upstream correspondence.
Usage: python -B rebuild_bands.py PATH/airway-read-counts.csv PATH/paired_model_comparison_16139.csv.gz
No fetches. No count matrix is saved. Default writes under results/ and checks the bundled bins.
"""
import csv, gzip, math, hashlib, sys, json
from pathlib import Path
from decimal import Decimal
from collections import defaultdict

ROOT=Path(__file__).resolve().parent
def verify(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(f"Unexpected file bytes: {path.name}. Check revision and line endings.")

def build(countfile, waldfile):
    if not __debug__: raise SystemExit("Use normal Python, without -O.")
    verify(countfile,"fe4e2a8ed1da5d12c61c2e066381a55420806e9b01d7f93160b3ca97118d6586")
    verify(waldfile,"c8a5d33c5cbac250354065f24977d8ed56da81fbf1d164bea715a30ea2af0701")
    rows=list(csv.reader(countfile.read_text(encoding='utf-8').splitlines()))
    assert len(rows)==9 and all(len(row)==33470 for row in rows)
    ids=[r[0] for r in rows[1:]]
    assert ids==['SRR10395'+n for n in ('08','09','12','13','16','17','20','21')]
    counts={c[0]:tuple(map(int,c[1:])) for c in list(zip(*rows))[1:]}
    assert len(counts)==33469 and all(min(v)>=0 for v in counts.values())
    kept={k:v for k,v in counts.items() if sum(x>=10 for x in v)>=4}
    assert len(kept)==16139
    assert sum(sum(v)>=10 for v in counts.values())==22369
    as_tsv=('gene_id\t'+'\t'.join(ids)+'\n'+''.join(k+'\t'+'\t'.join(map(str,v))+'\n' for k,v in kept.items())).encode()
    digest=hashlib.sha256(as_tsv).hexdigest()
    assert digest=='fbfdc13b2a17e16a33f152dcb1ac4ec4b384ad7359c7f3a9f9b8a65e4f5c9ff5'
    with gzip.open(waldfile,'rt',encoding='utf-8',newline='') as f:
        g=list(csv.DictReader(f))
    assert len(g)==len(kept) and {r['gene_id'] for r in g}==set(kept)
    pairs=sorted((Decimal(r['deseq2_wald_p']),r['gene_id']) for r in g)
    rank=max([0]+[i for i,(p,s) in enumerate(pairs,1) if 20*len(g)*p<=i])
    bh={s for p,s in pairs[:rank]}
    default={r['gene_id'] for r in g if r['deseq2_wald_padj_def05'] not in ('NA','') and Decimal(r['deseq2_wald_padj_def05'])<=Decimal('0.05')}
    def tsv(name):
        return list(csv.reader((ROOT/'inputs'/name).read_text(encoding='utf-8').splitlines(),delimiter='\t'))[1:]
    flags=dict(tsv('query.tsv'))
    chosen={k for k,v in flags.items() if v=='1'}
    assert len(flags)==13919 and set(flags)<=set(kept) and len(bh)==4068 and bh&flags.keys()==chosen
    assert len(chosen)==3811 and len(default)==4081
    assert len((default&flags.keys())-chosen)==24 and len(chosen-default)==8
    by_id=defaultdict(set)
    by_symbol=defaultdict(set)
    for k,sym in tsv('mapping.tsv'):
        by_id[k].add(sym)
        by_symbol[sym].add(k)
    assert set(by_id)==set(flags)
    single={k:next(iter(v)) for k,v in by_id.items() if len(v)==1 and len(by_symbol[next(iter(v))])==1}
    assert len(single)==len(set(single.values()))==13837 and len(single.keys()&chosen)==3790
    # Rank mean CPM exactly. 10^6 / 8 is positive and constant, as is the common denominator.
    totals=list(map(sum,zip(*counts.values())))
    common=math.lcm(*totals)
    def score(k):
        return sum(x*(common//tot) for x,tot in zip(counts[k],totals))
    ranked=sorted(single,key=lambda k:(score(k),k))
    tied=[]
    for h in range(1,8):
        i=(h*len(ranked)+7)//8
        if score(ranked[i])==score(ranked[i-1]): tied.append(h)
    bins={k:1+8*i//len(ranked) for i,k in enumerate(ranked)}
    content='source_id\tentity_id\toctile\n'+''.join(f'{k}\t{single[k]}\t{bins[k]}\n' for k in sorted(bins))
    out=ROOT/'results'
    out.mkdir(exist_ok=True)
    (out/'rebuilt_bands.tsv').write_bytes(content.encode())
    assert (ROOT/'inputs'/'bands.tsv').read_bytes()==content.encode()
    report=dict(features_in_count_table=len(counts),sum_at_least_10=22369,at_least_10_in_four=len(kept),
        reconstructed_counts_sha256=digest,matched_BH_selected=len(bh),matched_BH_selected_mapped=len(chosen),
        mapped_flags_compared=len(flags),matched_BH_disagreements=0,alternative_saved_default_selected=len(default),
        alternative_saved_default_selected_mapped=len(default&flags.keys()),alternative_gains_mapped=24,alternative_losses_mapped=8,
        one_to_one=len(single),one_to_one_selected=len(single.keys()&chosen),ties_at_octile_cuts=tied,
        CPM_denominators=totals,bins_match=True)
    print(json.dumps(report,indent=2))
if __name__=='__main__':
    if len(sys.argv)!=3: raise SystemExit(__doc__)
    build(*map(Path,sys.argv[1:]))
