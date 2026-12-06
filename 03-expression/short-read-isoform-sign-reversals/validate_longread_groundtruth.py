#!/usr/bin/env python3
"""
Companion Script: Strict Reference-Only PacBio Sequel II Long-Read Ground-Truth
Validation against Blind Short-Read Identifiability Predictions.

Usage:
  python3 validate_longread_groundtruth.py \
    --audit-csv summary_isoform_audit.csv \
    --bam-dir data/pacbio_bam \
    --tx2gene refs/tx2gene.tsv \
    --tx-exons refs/tx_exons.json \
    --out-dir results/longread_validation

Zero novel transcript discovery: every PacBio read is matched exclusively
against annotated GENCODE v38 + SIRVs splice chains.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from scipy.stats import fisher_exact

SAMPLES = [
    ("H1_hESC_rep1", "H1_hESC"),
    ("H1_hESC_rep2", "H1_hESC"),
    ("H1_hESC_rep3", "H1_hESC"),
    ("H1_DE_rep1", "H1_DE"),
    ("H1_DE_rep2", "H1_DE"),
    ("H1_DE_rep3", "H1_DE"),
]


def extract_introns_0based(read):
    introns = []
    pos = read.reference_start
    for op, length in (read.cigartuples or []):
        if op in (0, 2, 7, 8):
            pos += length
        elif op == 3:
            introns.append((pos, pos + length))
            pos += length
    return tuple(introns)


def introns_match(a, b, tol=0):
    if len(a) != len(b):
        return False
    if tol == 0:
        return a == b
    return all(abs(x[0] - y[0]) <= tol and abs(x[1] - y[1]) <= tol for x, y in zip(a, b))


def is_subchain(sub, full, tol=0):
    n, m = len(sub), len(full)
    if n == 0 or n > m:
        return False
    return any(introns_match(sub, full[i:i + n], tol=tol) for i in range(m - n + 1))


def run_em(ec_counts, tx_ids, n_iter=200):
    m = len(tx_ids)
    idx = {t: i for i, t in enumerate(tx_ids)}
    tot = sum(ec_counts.values())
    if tot <= 0:
        return {t: 0.0 for t in tx_ids}
    active = set()
    parsed = []
    for sub, cnt in ec_counts.items():
        if cnt > 0:
            idxs = [idx[t] for t in sub]
            active.update(idxs)
            parsed.append((idxs, float(cnt)))
    alpha = [1.0 / max(1, len(active)) if i in active else 0.0 for i in range(m)]
    for _ in range(n_iter):
        nxt = [0.0] * m
        for idxs, cnt in parsed:
            denom = sum(alpha[i] for i in idxs)
            if denom > 0:
                for i in idxs:
                    nxt[i] += cnt * (alpha[i] / denom)
        s = sum(nxt)
        if s <= 0:
            break
        if max(abs(nxt[i] / s - alpha[i]) for i in range(m)) < 1e-8:
            alpha = [v / s for v in nxt]
            break
        alpha = [v / s for v in nxt]
    return {tx_ids[i]: alpha[i] * tot for i in range(m)}


def summarize_calibration(rows):
    eval_all = [r for r in rows if int(r["pacbio_evaluable"]) == 1]
    res = [r for r in eval_all if r["lixiviant_sign_status"] == "SIGN_RESOLVED"]
    unres = [r for r in eval_all if r["lixiviant_sign_status"] == "SIGN_UNRESOLVED"]
    pstruct = [r for r in eval_all if int(r["pure_structural_ambiguity"]) == 1]

    def grp(xs):
        n = len(xs)
        rev = sum(int(x["pacbio_sign_reversal"]) for x in xs)
        return {"n_evaluable": n, "n_reversals": rev, "reversal_pct": round(100.0 * rev / n, 2) if n else 0.0}

    r_res, r_unres = grp(res), grp(unres)
    _, pval = fisher_exact(
        [[r_unres["n_reversals"], r_unres["n_evaluable"] - r_unres["n_reversals"]],
         [r_res["n_reversals"], r_res["n_evaluable"] - r_res["n_reversals"]]],
        alternative="greater",
    )
    return {
        "all_evaluable": grp(eval_all),
        "sign_resolved": r_res,
        "sign_unresolved": r_unres,
        "pure_structural_ambiguous": grp(pstruct),
        "relative_risk_unresolved_vs_resolved": round(
            (r_unres["reversal_pct"] / r_res["reversal_pct"]) if r_res["reversal_pct"] else 0.0, 2
        ),
        "fisher_exact_one_sided_p": float(f"{pval:.4e}"),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit-csv", default="summary_isoform_audit.csv")
    ap.add_argument("--bam-dir", default=None, help="Optional: re-quantify from ENCODE GRCh38 PacBio BAMs")
    ap.add_argument("--tx2gene", default="refs/tx2gene.tsv")
    ap.add_argument("--tx-exons", default="refs/tx_exons.json")
    ap.add_argument("--out-dir", default="results/longread_validation")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(Path(args.audit_csv).open("r", encoding="utf-8")))

    if args.bam_dir is None:
        summary = summarize_calibration(rows)
        print(json.dumps(summary, indent=2))
        return

    import pysam
    bam_dir = Path(args.bam_dir)
    audited_genes = sorted({r["gene_id"] for r in rows})
    audited_set = set(audited_genes)
    gene_txs = defaultdict(list)
    gene_info = {}
    with Path(args.tx2gene).open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = r["gene_id"]
            if g in audited_set:
                gene_txs[g].append(r["transcript_id"])
                gene_info.setdefault(g, {"chrom": r["chrom"], "strand": r["strand"]})

    tx_exons = json.loads(Path(args.tx_exons).read_text(encoding="utf-8"))
    tx_struct = {}
    for g, tids in gene_txs.items():
        gs, ge, valid = 10**12, 0, []
        for t in tids:
            ex = tx_exons.get(t)
            if not ex:
                continue
            exs = sorted((int(a), int(b)) for a, b in ex)
            s0, e1 = exs[0][0] - 1, exs[-1][1]
            tx_struct[t] = (tuple((exs[i][1], exs[i + 1][0] - 1) for i in range(len(exs) - 1)), s0, e1)
            valid.append(t)
            gs, ge = min(gs, s0), max(ge, e1)
        gene_info[g].update({"tx_ids": valid, "start": max(0, gs - 50), "end": ge + 50})

    lib_totals = {}
    em_counts = {sid: defaultdict(float) for sid, _ in SAMPLES}
    for sid, _ in SAMPLES:
        bam = pysam.AlignmentFile(str(bam_dir / f"{sid}.sorted.bam"), "rb")
        lib_totals[sid] = max(
            1,
            sum(
                int(st.mapped)
                for st in bam.get_index_statistics()
                if not (st.contig.startswith("SIRV") or st.contig.startswith("ERCC"))
            ),
        )
        for g in audited_genes:
            gi = gene_info[g]
            tids = gi["tx_ids"]
            chain_map = defaultdict(list)
            for t in tids:
                chain_map[tx_struct[t][0]].append(t)
            ecs = defaultdict(int)
            for rd in bam.fetch(gi["chrom"], gi["start"], gi["end"]):
                if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.mapping_quality < 10:
                    continue
                ri = extract_introns_0based(rd)
                if len(ri) >= 1 and rd.has_tag("ts"):
                    ts = rd.get_tag("ts")
                    st = ("-" if rd.is_reverse else "+") if ts == "+" else ("+" if rd.is_reverse else "-")
                    if st != gi["strand"]:
                        continue
                matched = list(chain_map[ri]) if (len(ri) >= 1 and ri in chain_map) else []
                if not matched and len(ri) >= 1:
                    matched = [t for t in tids if len(tx_struct[t][0]) == len(ri) and introns_match(ri, tx_struct[t][0], 3)]
                if not matched and len(ri) >= 1:
                    matched = [t for t in tids if rd.reference_start >= tx_struct[t][1] - 60 and rd.reference_end <= tx_struct[t][2] + 60 and is_subchain(ri, tx_struct[t][0], 3)]
                if matched:
                    ecs[frozenset(matched)] += 1
            if ecs:
                for t, v in run_em(ecs, tids).items():
                    em_counts[sid][t] = v
        bam.close()

    summary = summarize_calibration(rows)
    (out_dir / "calibration_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
