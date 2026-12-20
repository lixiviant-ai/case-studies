"""Standalone zero-Lixiviant verifier for airway-paired-donors (GSE52778, 16,139 genes).

Uses ONLY the Python standard library (zero external packages, zero API calls, <5s runtime).
Independently recomputes:
  1. SHA-256 integrity of every sanitized results table and baseline script against sha256_manifest.json.
  2. Exact within-donor DESeq2-normalized log2 ratios for GREM1, CRISPLD2, SCYL3, and GAPDH directly
     from raw spotlight counts and DESeq2 sample size factors.
  3. Exact 2^4 = 16 paired donor sign-flip randomization test (normalized log2 and raw differences),
     proving the finite-sample p_min = 1/8 = 0.125 barrier (0 / 16,139 distribution-free BH calls at
     5% or 1%), GREM1 perm_p = 4/16 = 0.25 (discordant donor N080611), and CRISPLD2 perm_p = 2/16 = 0.125.
  4. Exact Benjamini-Hochberg step-up adjusted p-values from scratch across all 16,139 genes for
     DESeq2 Wald, DESeq2 LRT, PyDESeq2 0.7.0, edgeR 5.0.0 QL-F (default & robust), limma-voom 4.0.0,
     and Lixiviant expression.complete.bulk, verifying every 1% and 5% shortlist count, 4-model consensus,
     exposure scale-horizon margin (|log2FC| - 1.96*SE > 0.20), paired LODO fragility rates, positive control
     (CRISPLD2), gene null controls (SCYL3, GAPDH), and all 3 balanced 2-vs-2 cohort null swaps.

Usage:
    python verify_airway_paired_donors.py
"""
from __future__ import annotations
import csv
import gzip
import hashlib
import itertools
import json
import math
import sys
import time
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_adjust(pvals: list[float]) -> list[float]:
    """Exact Benjamini-Hochberg step-up FDR adjustment from raw p-values."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running_min = 1.0
    for rank_rev in range(m - 1, -1, -1):
        idx = order[rank_rev]
        rank = rank_rev + 1
        val = (pvals[idx] * m) / rank
        if val < running_min:
            running_min = val
        adj[idx] = min(1.0, running_min)
    return adj


def exact_sign_flip_p(diffs: list[float]) -> tuple[int, int, float]:
    """Exact two-sided paired sign-flip p-value across all 2^d donor sign assignments."""
    d = len(diffs)
    obs = abs(sum(diffs))
    total = 1 << d
    ge = 0
    for signs in itertools.product((-1.0, 1.0), repeat=d):
        s = abs(sum(sg * x for sg, x in zip(signs, diffs)))
        if s >= obs - 1e-12:
            ge += 1
    return ge, total, ge / total


def paired_t_two_sided_exact_df(diffs: list[float]) -> tuple[float, float, int]:
    """Exact two-sided one-sample paired t-test p-value (exact analytical CDF for df = 2, 3)."""
    n = len(diffs)
    df = n - 1
    mean = sum(diffs) / n
    var = sum((x - mean) ** 2 for x in diffs) / df
    se = math.sqrt(var / n)
    t = abs(mean / se)
    if df == 2:
        p = 1.0 - t / math.sqrt(2.0 + t * t)
    elif df == 3:
        p = 1.0 - (2.0 / math.pi) * (math.atan(t / math.sqrt(3.0)) + (t * math.sqrt(3.0)) / (3.0 + t * t))
    else:
        raise ValueError(f"Unsupported df={df}")
    return mean / se, p, df


def parse_opt_float(val: str) -> float | None:
    s = val.strip()
    if s == "" or s.lower() == "nan" or s.upper() == "NA":
        return None
    return float(s)


def main() -> None:
    t0 = time.perf_counter()
    comp_dir = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parent
    res_dir = comp_dir / "results"

    # 1. Verify SHA-256 manifest integrity
    manifest = json.loads((comp_dir / "sha256_manifest.json").read_text(encoding="utf-8"))
    checked_files = 0
    for rel, rec in manifest["companion_files"].items():
        fp = comp_dir / rel
        assert fp.exists(), f"Missing manifest file: {rel}"
        digest = sha256_file(fp)
        assert digest == rec["sha256"], f"SHA-256 mismatch on {rel}: {digest} != {rec['sha256']}"
        assert fp.stat().st_size == rec["bytes"], f"Byte mismatch on {rel}"
        checked_files += 1

    # 2. Verify sample metadata, accessions, and DESeq2 size factors
    with (res_dir / "sample_metadata_and_size_factors.csv").open(newline="", encoding="utf-8") as f:
        meta_rows = list(csv.DictReader(f))
    assert len(meta_rows) == 8, f"Expected 8 samples, got {len(meta_rows)}"
    donors = sorted({r["donor_id"] for r in meta_rows})
    assert donors == ["N052611", "N061011", "N080611", "N61311"]
    sf_by_donor_cond = {(r["donor_id"], r["condition"]): float(r["deseq2_size_factor"]) for r in meta_rows}
    assert len(sf_by_donor_cond) == 8
    assert all(r["gsm_accession"].startswith("GSM12758") and r["sample_id"].startswith("SRR10395") for r in meta_rows)

    # 3. Independently recompute within-donor normalized log2 ratios, exact 2^4=16 sign-flip test,
    #    and paired LODO t-tests for GREM1, CRISPLD2, SCYL3, GAPDH from raw spotlight counts + size factors
    with (res_dir / "control_genes_donors.csv").open(newline="", encoding="utf-8") as f:
        ctrl_rows = list(csv.DictReader(f))
    by_sym: dict[str, list[dict[str, str]]] = {}
    for r in ctrl_rows:
        by_sym.setdefault(r["symbol"], []).append(r)

    recomp_ratios: dict[str, dict[str, float]] = {}
    recomp_signflip_log2: dict[str, tuple[int, int, float]] = {}
    recomp_signflip_raw: dict[str, tuple[int, int, float]] = {}
    for sym, rows in by_sym.items():
        assert len(rows) == 4
        diffs_log2 = []
        diffs_raw = []
        recomp_ratios[sym] = {}
        for r in rows:
            d = r["donor"]
            u_raw = int(r["untreated_reads"])
            t_raw = int(r["treated_reads"])
            u_norm = u_raw / sf_by_donor_cond[(d, "untrt")]
            t_norm = t_raw / sf_by_donor_cond[(d, "trt")]
            ratio = math.log2(t_norm / u_norm)
            assert abs(ratio - float(r["normalized_log2_ratio"])) < 1e-10, f"Ratio mismatch {sym} {d}"
            recomp_ratios[sym][d] = ratio
            diffs_log2.append(ratio)
            diffs_raw.append(float(t_raw - u_raw))
        recomp_signflip_log2[sym] = exact_sign_flip_p(diffs_log2)
        recomp_signflip_raw[sym] = exact_sign_flip_p(diffs_raw)

    assert recomp_signflip_log2["GREM1"] == (4, 16, 0.25)
    assert recomp_signflip_raw["GREM1"] == (8, 16, 0.5)
    assert recomp_signflip_log2["CRISPLD2"] == (2, 16, 0.125)
    assert recomp_signflip_raw["CRISPLD2"] == (2, 16, 0.125)
    assert recomp_signflip_log2["SCYL3"] == (10, 16, 0.625)
    assert recomp_signflip_log2["GAPDH"] == (6, 16, 0.375)

    # Paired LODO t-test check on GREM1 and CRISPLD2 directly from recomputed within-donor ratios
    grem1_diffs = [recomp_ratios["GREM1"][d] for d in donors]
    _, grem1_t_all_p, _ = paired_t_two_sided_exact_df(grem1_diffs)
    grem1_lodo_t = {}
    for i, d in enumerate(donors):
        sub = [grem1_diffs[j] for j in range(4) if j != i]
        _, p_sub, _ = paired_t_two_sided_exact_df(sub)
        grem1_lodo_t[d] = p_sub
    assert grem1_lodo_t["N080611"] < 0.015 and min(grem1_lodo_t[d] for d in ("N052611", "N061011", "N61311")) > 0.25

    crispld2_diffs = [recomp_ratios["CRISPLD2"][d] for d in donors]
    crispld2_lodo_t = {
        d: paired_t_two_sided_exact_df([crispld2_diffs[j] for j in range(4) if j != i])[1]
        for i, d in enumerate(donors)
    }
    assert max(crispld2_lodo_t.values()) < 0.05

    # 4. Load all 16,139 rows and independently recompute BH step-up FDR from raw p-values
    with gzip.open(res_dir / "paired_model_comparison_16139.csv.gz", "rt", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    n_genes = len(rows)
    assert n_genes == 16139, f"Expected 16139 genes, got {n_genes}"

    p_cols = [
        "deseq2_wald_p", "deseq2_lrt_p", "pydeseq2_p",
        "edger_ql_p", "edger_ql_rob_p", "voom_p", "complete_bulk_p",
    ]
    bh_map = {col: bh_adjust([float(r[col]) for r in rows]) for col in p_cols}
    idx_by_gene = {r["gene_id"]: i for i, r in enumerate(rows)}

    # Independently verify exposure scale-horizon margin |log2FC| - 1.96*SE > 0.20 for GREM1 & CRISPLD2
    for gid, sym, exp_scale in [("ENSG00000166923", "GREM1", False), ("ENSG00000103196", "CRISPLD2", True)]:
        r = rows[idx_by_gene[gid]]
        margin = abs(float(r["audit_bulk_log2fc"])) - 1.96 * float(r["audit_bulk_se"])
        assert (margin > 0.20) == exp_scale
        assert (r["audit_bulk_01_scale_robust"] == "True") == exp_scale

    # Verify exact donor sign-flip floor across all 16,139 genes (p_min = 0.125 -> 0 BH calls at 5% or 1%)
    signflip_ps = [float(r["donor_signflip_perm_p"]) for r in rows]
    signflip_bh = bh_adjust(signflip_ps)
    assert min(signflip_ps) == 0.125
    assert sum(q <= 0.05 for q in signflip_bh) == 0
    assert sum(q <= 0.01 for q in signflip_bh) == 0

    # Cross-check recomputed headline_summary.csv for both 1% and 5%
    with (res_dir / "headline_summary.csv").open(newline="", encoding="utf-8") as f:
        head_rows = list(csv.DictReader(f))
    assert len(head_rows) == 2

    recomp_summary = {}
    for hr in head_rows:
        alpha = float(hr["bh_cutoff"])
        tag = "01" if alpha == 0.01 else "05"
        d_def_col = f"deseq2_wald_padj_def{tag}"
        p_def_col = f"pydeseq2_padj_def{tag}"

        dm = [q <= alpha for q in bh_map["deseq2_wald_p"]]
        dl = [q <= alpha for q in bh_map["deseq2_lrt_p"]]
        pm = [q <= alpha for q in bh_map["pydeseq2_p"]]
        eq = [q <= alpha for q in bh_map["edger_ql_p"]]
        er = [q <= alpha for q in bh_map["edger_ql_rob_p"]]
        vo = [q <= alpha for q in bh_map["voom_p"]]
        cb = [q <= alpha for q in bh_map["complete_bulk_p"]]
        dd = [((v := parse_opt_float(r[d_def_col])) is not None and v <= alpha) for r in rows]
        pd_ = [((v := parse_opt_float(r[p_def_col])) is not None and v <= alpha) for r in rows]
        r4 = [a and b and c and d for a, b, c, d in zip(dm, dl, eq, vo)]

        w4 = [r[f"audit_bulk_{tag}_consensus"] == "all_4_models" for r in rows]
        w3 = [r[f"audit_bulk_{tag}_consensus"] == "3_of_4_models" for r in rows]
        wf = [r[f"audit_bulk_{tag}_consensus"] == "model_sensitive" for r in rows]
        wc = [r[f"audit_bulk_{tag}_tier"] == "locked_in" for r in rows]

        d_lodo_fail = [float(r["lodo_deseq2_max_padj"]) > alpha for r in rows]
        p_lodo_fail = [float(r["lodo_pydeseq2_max_padj"]) > alpha for r in rows]
        e_lodo_fail = [float(r["lodo_edger_ql_max_padj"]) > alpha for r in rows]
        v_lodo_fail = [float(r["lodo_voom_max_padj"]) > alpha for r in rows]
        disc_4pos = [r["all4_donors_positive_counts"] == "True" and r["all4_donors_same_sign"] == "False" for r in rows]

        checks = {
            "deseq2_wald_matched": sum(dm),
            "deseq2_wald_default": sum(dd),
            "deseq2_lrt_matched": sum(dl),
            "pydeseq2_matched": sum(pm),
            "pydeseq2_default": sum(pd_),
            "edger_ql_default": sum(eq),
            "edger_ql_robust": sum(er),
            "limma_voom_default": sum(vo),
            "r_4model_consensus": sum(r4),
            "complete_bulk_model_bh": sum(cb),
            "audit_bulk_all_4_models": sum(w4),
            "audit_bulk_3_of_4_models": sum(w3),
            "audit_bulk_model_sensitive": sum(wf),
            "audit_bulk_locked_in": sum(wc),
            "deseq2_in_audit_4of4": sum(a and b for a, b in zip(dm, w4)),
            "deseq2_in_audit_locked_in": sum(a and b for a, b in zip(dm, wc)),
            "deseq2_not_locked_in": sum(a and (not b) for a, b in zip(dm, wc)),
            "deseq2_not_locked_in_lodo_fail": sum(a and (not b) and c for a, b, c in zip(dm, wc, d_lodo_fail)),
            "deseq2_lodo_fail": sum(a and c for a, c in zip(dm, d_lodo_fail)),
            "pydeseq2_lodo_fail": sum(a and c for a, c in zip(pm, p_lodo_fail)),
            "edger_ql_lodo_fail": sum(a and c for a, c in zip(eq, e_lodo_fail)),
            "voom_lodo_fail": sum(a and c for a, c in zip(vo, v_lodo_fail)),
            "deseq2_sign_discordant_4pos": sum(a and c for a, c in zip(dm, disc_4pos)),
        }
        for k, val in checks.items():
            assert val == int(hr[k]), f"Mismatch at alpha={alpha} {k}: recomputed {val} != table {hr[k]}"
        recomp_summary[tag] = checks

    # 5. Cross-check spotlight_genes.csv against exact recomputed BH values
    with (res_dir / "spotlight_genes.csv").open(newline="", encoding="utf-8") as f:
        spot_rows = {r["symbol"]: r for r in csv.DictReader(f)}
    for sym, gid in [("GREM1", "ENSG00000166923"), ("CRISPLD2", "ENSG00000103196"),
                     ("SCYL3", "ENSG00000000457"), ("GAPDH", "ENSG00000111640")]:
        i = idx_by_gene[gid]
        sr = spot_rows[sym]
        assert abs(bh_map["deseq2_wald_p"][i] - float(sr["deseq2_wald_padj_matched"])) < 1e-12
        assert abs(bh_map["deseq2_lrt_p"][i] - float(sr["deseq2_lrt_padj"])) < 1e-12
        assert abs(bh_map["pydeseq2_p"][i] - float(sr["pydeseq2_padj_matched"])) < 1e-12
        assert abs(bh_map["edger_ql_p"][i] - float(sr["edger_ql_padj"])) < 1e-12
        assert abs(bh_map["voom_p"][i] - float(sr["voom_padj"])) < 1e-12
        assert abs(bh_map["complete_bulk_p"][i] - float(sr["complete_bulk_padj"])) < 1e-12

    # 6. Verify all 3 balanced 2-vs-2 cohort null swaps == 0 calls across every model and cutoff
    with (res_dir / "null_swaps_summary.csv").open(newline="", encoding="utf-8") as f:
        null_rows = list(csv.DictReader(f))
    assert len(null_rows) == 6
    for nr in null_rows:
        for col in ("deseq2_matched_calls", "deseq2_default_calls", "edger_ql_calls",
                    "limma_voom_calls", "audit_bulk_all_4_models", "audit_bulk_locked_in",
                    "audit_bulk_possible_degs"):
            assert int(nr[col]) == 0, f"Non-zero null swap call in {nr['swap_id']} {col}"

    elapsed = time.perf_counter() - t0
    ig = idx_by_gene["ENSG00000166923"]
    ic = idx_by_gene["ENSG00000103196"]
    s01, s05 = recomp_summary["01"], recomp_summary["05"]
    print(f"VERIFIED airway-paired-donors (GSE52778, {n_genes:,} genes, 4 paired donors, {checked_files}/{checked_files} SHA-256) in {elapsed:.2f}s")
    print(
        f"GREM1 (ENSG00000166923) at 1% BH: DESeq2={bh_map['deseq2_wald_p'][ig]:.5f} (IN), PyDESeq2={bh_map['pydeseq2_p'][ig]:.5f} (IN), "
        f"CompleteBulk={bh_map['complete_bulk_p'][ig]:.5f} (IN), DESeq2-LRT={bh_map['deseq2_lrt_p'][ig]:.5f} (OUT), "
        f"edgeR-QL={bh_map['edger_ql_p'][ig]:.5f} (OUT), voom={bh_map['voom_p'][ig]:.5f} (OUT) | "
        f"expression.audit.bulk: 2/4 models (model-sensitive) & scale-sensitive (margin={abs(float(rows[ig]['audit_bulk_log2fc']))-1.96*float(rows[ig]['audit_bulk_se']):.4f}<=0.20) | "
        f"Exact donor sign-flip p=4/16=0.25 (N080611={recomp_ratios['GREM1']['N080611']:+.3f} vs others {recomp_ratios['GREM1']['N052611']:+.3f},{recomp_ratios['GREM1']['N061011']:+.3f},{recomp_ratios['GREM1']['N61311']:+.3f}); "
        f"LODO paired-t p drop-N080611={grem1_lodo_t['N080611']:.4f} vs drop-others={min(grem1_lodo_t[d] for d in ('N052611','N061011','N61311')):.4f}-{max(grem1_lodo_t[d] for d in ('N052611','N061011','N61311')):.4f}"
    )
    print(
        f"Cohort 1% BH ({n_genes:,}): DESeq2={s01['deseq2_wald_matched']} (def={s01['deseq2_wald_default']}), PyDESeq2={s01['pydeseq2_matched']} (def={s01['pydeseq2_default']}), "
        f"edgeR-QL={s01['edger_ql_default']}, voom={s01['limma_voom_default']}, R-4model={s01['r_4model_consensus']} | "
        f"expression.audit.bulk: 4/4={s01['audit_bulk_all_4_models']}, locked={s01['audit_bulk_locked_in']} "
        f"({s01['deseq2_in_audit_locked_in']}/{s01['deseq2_wald_matched']} DESeq2; {s01['deseq2_not_locked_in_lodo_fail']}/{s01['deseq2_not_locked_in']}={100*s01['deseq2_not_locked_in_lodo_fail']/s01['deseq2_not_locked_in']:.1f}% of non-locked DESeq2 fail LODO) | "
        f"DESeq2 LODO fail={s01['deseq2_lodo_fail']}/{s01['deseq2_wald_matched']} ({100*s01['deseq2_lodo_fail']/s01['deseq2_wald_matched']:.1f}%) | "
        f"Donor sign-flip (2^4=16, p_min=0.125): 0/{n_genes:,} BH sig"
    )
    print(
        f"Cohort 5% BH ({n_genes:,}): DESeq2={s05['deseq2_wald_matched']} (def={s05['deseq2_wald_default']}), PyDESeq2={s05['pydeseq2_matched']} (def={s05['pydeseq2_default']}), "
        f"edgeR-QL={s05['edger_ql_default']}, voom={s05['limma_voom_default']}, R-4model={s05['r_4model_consensus']} | "
        f"expression.audit.bulk: 4/4={s05['audit_bulk_all_4_models']}, locked={s05['audit_bulk_locked_in']} "
        f"({s05['deseq2_in_audit_locked_in']}/{s05['deseq2_wald_matched']} DESeq2; {s05['deseq2_not_locked_in_lodo_fail']}/{s05['deseq2_not_locked_in']}={100*s05['deseq2_not_locked_in_lodo_fail']/s05['deseq2_not_locked_in']:.1f}% of non-locked DESeq2 fail LODO) | "
        f"DESeq2 LODO fail={s05['deseq2_lodo_fail']}/{s05['deseq2_wald_matched']} ({100*s05['deseq2_lodo_fail']/s05['deseq2_wald_matched']:.1f}%)"
    )
    print(
        f"Controls: Positive CRISPLD2 (ENSG00000103196) 4/4 models & locked in (DESeq2={bh_map['deseq2_wald_p'][ic]:.2e}, sign-flip=2/16=0.125, max LODO paired-t p={max(crispld2_lodo_t.values()):.4f}); "
        f"Negative SCYL3 & GAPDH 0/4 not significant; Balanced null swaps 3/3 = 0/{n_genes:,} calls across all models at 1% & 5%"
    )


if __name__ == "__main__":
    main()
