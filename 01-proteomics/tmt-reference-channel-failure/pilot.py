"""Frozen MSstatsTMT teaching example. Local reference sensitivity only.
Use python pilot.py --fetch once, or supply --source /path/to/input.pd.rda.
This script never calls an analysis service. Python 3.10+ standard library.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
from itertools import combinations
import math
from pathlib import Path
import statistics
import struct
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
REV = "f19cc088e979b3b8d4b657de60778f9266055466"
URL = f"https://raw.githubusercontent.com/bioc/MSstatsTMT/{REV}/data/input.pd.rda"
DIGEST = "3803ec126bb93dc050c81991862817f4de11fec5bb1d5f80c907169367b51e16"
REFS = ("126", "131")
MIX = tuple(f"Mixture{i}" for i in range(1, 6))
TECH = ("1", "2", "3")
THRESHOLDS = (0.025, 0.05, 0.1, 0.2)
NAMES = "ProteinName PeptideSequence Charge PSM Mixture TechRepMixture Run Channel BioReplicate Condition Intensity".split()

def require(ok, message):
    if not ok:
        raise ValueError(message)

def digest_ok(data):
    require(hashlib.sha256(data).hexdigest() == DIGEST, "Wrong package file. Use the pinned release blob.")

def columns(data):
    # Strict reader for only this one public R object, checked before decoding.
    # Does not run R code or load external classes.
    digest_ok(data)
    f = io.BytesIO(gzip.decompress(data))
    def number():
        return struct.unpack(">i", f.read(4))[0]
    def chars():
        require(number() % 256 == 9, "string required")
        n = number()
        require(n >= 0, "missing label")
        return f.read(n).decode("utf8")
    def attr(name):
        require((number(), number(), chars()) == (1026, 1, name), name)
    def strings():
        require(number() == 16, "character vector")
        return [chars() for _ in range(number())]
    require(f.read(7) == b"RDX3\nX\n", "unexpected header")
    require(number() == 3, "wrong version")
    f.read(8)
    require(f.read(number()) == b"UTF-8", "encoding")
    attr("input.pd")
    require((number() % 256, number()) == (19, 11), "unexpected data frame")
    values = [strings() for _ in range(9)]
    require(number() == 781, "expected factor")
    n = number()
    codes = struct.unpack(f">{n}i", f.read(4*n))
    attr("levels")
    levels = strings()
    values.append([levels[i-1] for i in codes])
    attr("class")
    require(strings() == ["factor"] and number() == 254, "unexpected condition")
    require((number(), number()) == (14, n), "intensity")
    values.append(struct.unpack(f">{n}d", f.read(8*n)))
    attr("names")
    require(strings() == NAMES and all(len(x) == n for x in values), "fields/lengths")
    return values

def table(dest, name, rows):
    with (dest / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for rec in rows:
            w.writerow({k:(f"{v:.10f}" if isinstance(v,float) else v) for k,v in rec.items()})

def analyse(data, dest):
    dest.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(dict)
    channel_map, run_map = {}, {}
    missing = Counter()
    fields = columns(data)
    for p, peptide, charge, feature, m, t, run, ch, bio, cond, x in zip(*fields):
        require(m in MIX and t in TECH, "mixture/run")
        require(run_map.setdefault((m,t),run) == run, "run collision")
        require(channel_map.setdefault((m,ch),cond) == cond, "conflicting label")
        require((cond == "Norm") == (ch in REFS), "reference assignment")
        panel = groups[p,m,t,feature]
        require(ch not in panel, "duplicate feature-channel")
        panel[ch] = x
        if not math.isfinite(x) or x <= 0:
            missing[ch] += 1
    require(len(set(run_map.values())) == 15 and len(channel_map) == 50, "run map")
    proteins = sorted(set(fields[0]))
    channels = sorted(set(fields[7]))
    require(len(channels)==10 and len(proteins)==10, "data size")
    for m in MIX:
        require(Counter(channel_map[m,c] for c in channels) ==
                Counter({c:2 for c in ("1","0.667","0.5","0.125","Norm")}), "assignment")
    table(dest,"channel_map.csv",[dict(mixture=m,channel=c,condition=channel_map[m,c])
                                  for m in MIX for c in channels])
    totals = defaultdict(list)
    n_all = Counter()
    for (p,m,t,_), panel in groups.items():
        require(sorted(panel) == channels, "incomplete key set")
        n_all[p,m,t] += 1
        if all(math.isfinite(x) and x > 0 for x in panel.values()):
            totals[p,m,t].append(panel)
    def mean(xs):
        return statistics.fmean(xs)
    # Define a point contrast with the same nominal input level (0.5) in both plexes.
    normalized, audit, run_log = {}, [], []
    for p in proteins:
        for m in MIX:
            by_mask = defaultdict(list)
            for t in TECH:
                kept = totals[p,m,t]
                require(kept, "missing protein x run")
                sums = {c:math.fsum(row[c] for row in kept) for c in channels}
                sample = mean(sums[c] for c in channels if channel_map[m,c]=="0.5")
                both = mean(sums[c] for c in REFS)
                for drop in ("none", *REFS):
                    denom = mean(sums[c] for c in REFS if c!=drop)
                    by_mask[drop].append(math.log2(sample/denom))
                run_log.append(dict(protein=p,mixture=m,tech=t,panels=n_all[p,m,t],
                    retained=len(kept),excluded=n_all[p,m,t]-len(kept),
                    log2_both=math.log2(sample/both),log2_drop126=math.log2(sample/sums["131"]),
                    log2_drop131=math.log2(sample/sums["126"])))
            for drop,xs in by_mask.items():
                normalized[p,m,drop] = mean(xs)
            z = normalized[p,m,"none"]
            audit.append(dict(protein=p,mixture=m,both=z,drop126=normalized[p,m,"126"],
                     drop131=normalized[p,m,"131"],shift_drop126=normalized[p,m,"126"]-z,
                     shift_drop131=normalized[p,m,"131"]-z,
                     min_panels_per_run=min(len(totals[p,m,t]) for t in TECH)))
    table(dest,"run_summary.csv",run_log)
    for rec in audit:
        rec["abs_log2_ref_gap"]=abs(rec["drop126"]-rec["drop131"])
    table(dest,"plex_summary.csv",audit)
    gap_grid=[]
    for eps in (0.01,0.02,0.025,0.03,0.05,0.1,0.15):
        flagged=[r for r in audit if r["abs_log2_ref_gap"]>2*eps]
        per_protein=Counter(r["protein"] for r in flagged)
        gap_grid.append(dict(assumed_per_reference_bound=eps,max_compatible_gap=2*eps,
            protein_plexes=len(audit),exceeding=len(flagged),distinct_proteins=len(per_protein),
            distinct_mixtures=len({r["mixture"] for r in flagged}),
            proteins_exceeding_in_multiple_plexes=sum(q>1 for q in per_protein.values())))
    table(dest,"agreement_screen.csv",gap_grid)
    details, pairs = [], []
    for p in proteins:
        for a,b in combinations(MIX,2):
            full = normalized[p,a,"none"]-normalized[p,b,"none"]
            cases = []
            for m in MIX:
                for c in REFS:
                    masked = normalized[p,a,c if m==a else "none"]-normalized[p,b,c if m==b else "none"]
                    change = masked - full
                    affected = m in (a,b)
                    require(affected or change==0, "unrelated plex changed comparison")
                    rec = dict(protein=p,left=a,right=b,omit_plex=m,omit_channel=c,
                               endpoint=int(affected),both=full,after=masked,
                               change=change,absolute_shift=abs(change),strict_sign_flip=int(full*masked<0))
                    details.append(rec)
                    if affected:
                        cases.append(rec)
            worst = max(cases,key=lambda r:r["absolute_shift"])
            outcomes = [r["after"] for r in cases]
            pairs.append(dict(protein=p,left=a,right=b,both=full,
                min_after=min(outcomes),max_after=max(outcomes),worst_omit=worst["omit_plex"]+"-"+worst["omit_channel"],
                worst_after=worst["after"],max_abs_shift=worst["absolute_shift"],
                any_sign_flip=int(any(r["strict_sign_flip"] for r in cases)),
                min_panels_per_run=min(len(totals[p,m,t]) for m in (a,b) for t in TECH)))
    table(dest,"known_deletions.csv",details)
    table(dest,"protein_pairs.csv",pairs)
    grid=[]
    for minimum in (1,2,5):
        eligible=[r for r in pairs if r["min_panels_per_run"]>=minimum]
        keep={(r["protein"],r["left"],r["right"]) for r in eligible}
        relevant=[r for r in details if r["endpoint"] and (r["protein"],r["left"],r["right"]) in keep]
        for tau in THRESHOLDS:
            grid.append(dict(min_panels=minimum,shift_limit=tau,pairs=len(eligible),
                any_shift_gt_limit=sum(r["max_abs_shift"]>tau for r in eligible),
                every_shift_le_limit=sum(r["max_abs_shift"]<=tau for r in eligible),
                endpoint_deletions=len(relevant),deletions_gt_limit=sum(r["absolute_shift"]>tau for r in relevant),
                pairs_with_sign_flip=sum(r["any_sign_flip"] for r in eligible),
                pairs_with_baseline_abs_gt_limit=sum(abs(r["both"])>tau for r in eligible),
                those_with_sign_flip=sum(abs(r["both"])>tau and r["any_sign_flip"] for r in eligible)))
    table(dest,"sensitivity.csv",grid)
    n_retained=sum(map(len,totals.values()))
    summary = dict(rows=len(fields[0]),missing_or_nonpositive=sum(missing.values()),
                   reference_missing_or_nonpositive=sum(missing[c] for c in REFS),panels=len(groups),
                   complete=n_retained,excluded=len(groups)-n_retained,
                   protein_runs=len(run_log),protein_plexes=len(audit),eligible_pairs=len(pairs),
                   physical_masks=len(MIX)*len(REFS),pair_mask_rows=len(details),
                   endpoint_rows=sum(row["endpoint"] for row in details))
    table(dest,"flow.csv",[summary])
    print(summary)
    print("Maximum over four relevant single deletions")
    print(grid[2])
    print("Most sensitive pair and first ordered tie choice")
    print(max(pairs,key=lambda r:r["max_abs_shift"]))
    return grid

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"local"/"input.pd.rda")
    p.add_argument("--fetch",action="store_true",help="download only the pinned public R object if absent")
    p.add_argument("--out",type=Path,default=ROOT/"replayed")
    opts=p.parse_args()
    if opts.fetch and not opts.source.exists():
        with urlopen(URL,timeout=90) as response:
            data=response.read(2_000_000)
        digest_ok(data)
        opts.source.parent.mkdir(exist_ok=True,parents=True)
        with opts.source.open("xb") as f:
            f.write(data)
    if not opts.source.exists():
        p.error("Supply --source or use --fetch. See README.md.")
    analyse(opts.source.read_bytes(),opts.out)

if __name__=="__main__":
    main()
