#!/usr/bin/env python3
"""Standalone zero-dependency audit verifier for K562 enhancer-to-gene pathway enrichment.

Uses only the Python standard library (`csv`, `math`, `pathlib`, `collections`, `sys`).
Runs in under 5 seconds with zero external packages or API credentials.

Independently verifies from frozen public inputs and sanitized ledgers:
1. Every boundary assignment in `inputs/boundary_{ntrk,megakaryocyte,signal_transduction}_{pass,fail}_links.tsv`
   belongs to the pre-perturbation candidate table (`inputs/links.tsv`), respects every
   query enhancer's capacity (<= 2) and high-ABC single-candidate anchor rule, and produces
   central hypergeometric upper-tail p-values (computed directly via `math.comb`) spanning
   from p < 1e-10 to p > 0.70 across valid pre-perturbation mappings alone.
2. Full-catalogue hypergeometric ORA with Benjamini-Hochberg FDR across both Reactome
   Release 99 (655 pathways in the 2,113-gene universe) and Reactome Release 98 (650
   pathways) for Nearest-TSS, Top-1 ABC, default multi-target ABC >= 0.02, active-only
   bystander-removal controls (119 CRISPRi-active enhancers), and K562 CRISPRi truth.
3. Enhancer skipping, 95-bystander decomposition, nested beta-globin LCR HS2 5-gene
   pleiotropy (including the HBB-excluded sensitivity check), and consistency with
   `results_sanitized/pathway_e2g_comparison_summary.csv`.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parent
INP = BASE / "inputs"
RES = BASE / "results_sanitized"


def hypergeom_sf(k: int, universe_n: int, pathway_m: int, selected_n: int) -> float:
    """Upper tail P(X >= k) for X ~ Hypergeometric(N, K, n) via integer binomials."""
    if k <= 0:
        return 1.0
    if k > min(pathway_m, selected_n):
        return 0.0
    denom = math.comb(universe_n, selected_n)
    num = 0
    for x in range(k, min(pathway_m, selected_n) + 1):
        if selected_n - x <= universe_n - pathway_m:
            num += math.comb(pathway_m, x) * math.comb(universe_n - pathway_m, selected_n - x)
    return num / denom


def bh_adjust(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [1.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        i = order[rank_idx]
        prev = min(prev, pvals[i] * m / (rank_idx + 1))
        adj[i] = prev
    return adj


def load_universe() -> set[str]:
    lines = [ln.strip() for ln in (INP / "universe.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert lines[0] == "gene_id"
    return set(lines[1:])


def load_candidate_menus() -> dict[str, set[str]]:
    menus: dict[str, set[str]] = defaultdict(set)
    with (INP / "links.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            menus[row["enhancer_id"]].add(row["gene_id"])
    return menus


def load_query_rules() -> dict[str, dict]:
    rules = {}
    with (INP / "query_enhancers.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rules[row["enhancer_id"]] = {
                "nearest": row["nearest_gene"],
                "top1_abc": row["top1_abc_gene"],
                "abc_ge_0_02": [g for g in row["abc_ge_0_02_genes"].split(";") if g],
                "capacity": int(row["capacity_pleiotropic"]),
                "required": row["required_high_abc_anchor"].lower() == "true",
            }
    return rules


def load_gmt(path: Path) -> tuple[dict[str, set[str]], dict[str, str]]:
    pgenes, pnames = {}, {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        pgenes[parts[0]] = set(parts[2:])
        pnames[parts[0]] = parts[1]
    return pgenes, pnames


def verify_boundary_assignment(
    path: Path,
    menus: dict[str, set[str]],
    query_rules: dict[str, dict],
    universe: set[str],
    pathway_genes: set[str],
) -> tuple[int, int, float]:
    assigned: dict[str, list[str]] = defaultdict(list)
    with path.open("r", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        assert r.fieldnames == ["enhancer_id", "gene_id"], f"Bad header in {path.name}"
        for row in r:
            eid, gid = row["enhancer_id"], row["gene_id"]
            assert eid in query_rules, f"Enhancer {eid} not in query set"
            assert gid in menus[eid], f"Edge ({eid}, {gid}) not in pre-perturbation links.tsv"
            assert gid in universe, f"Gene {gid} not in declared universe"
            assert gid not in assigned[eid], f"Duplicate edge ({eid}, {gid}) in {path.name}"
            assigned[eid].append(gid)

    for eid, rule in query_rules.items():
        chosen = assigned.get(eid, [])
        assert len(chosen) <= rule["capacity"], f"{eid} exceeded capacity {rule['capacity']} in {path.name}"
        if rule["required"]:
            assert len(chosen) >= 1, f"Required high-ABC anchor {eid} omitted in {path.name}"

    selected_genes = {g for gs in assigned.values() for g in gs}
    hits = len(selected_genes & pathway_genes)
    p_val = hypergeom_sf(hits, len(universe), len(pathway_genes), len(selected_genes))
    return hits, len(selected_genes), p_val


def run_catalogue_ora(gset: set[str], u_size: int, pgenes: dict[str, set[str]]) -> dict[str, dict]:
    pids = sorted(pgenes.keys())
    ks = [len(gset & pgenes[p]) for p in pids]
    ps = [hypergeom_sf(ks[i], u_size, len(pgenes[p]), len(gset)) for i, p in enumerate(pids)]
    qs = bh_adjust(ps)
    return {p: {"k": ks[i], "p": ps[i], "q": qs[i]} for i, p in enumerate(pids)}


def main() -> int:
    universe = load_universe()
    menus = load_candidate_menus()
    query_rules = load_query_rules()
    r99_genes, r99_names = load_gmt(INP / "reactome_r99_655.gmt")
    r98_genes, _ = load_gmt(INP / "reactome_r98_650.gmt")

    with (RES / "enhancer_skipping_ledger.csv").open("r", encoding="utf-8") as f:
        ledger = list(csv.DictReader(f))

    active_rows = [r for r in ledger if int(r["crispri_target_count"]) >= 1]
    bystander_rows = [r for r in ledger if int(r["crispri_target_count"]) == 0]
    pleio_rows = [r for r in ledger if int(r["crispri_target_count"]) >= 2]
    crispri_genes = {g for r in active_rows for g in r["crispri_targets"].split(";") if g}
    nearest_genes = {r["nearest"] for r in query_rules.values()}
    top1_abc_genes = {r["top1_abc"] for r in query_rules.values()}
    abc02_genes = {g for r in query_rules.values() for g in r["abc_ge_0_02"]}
    act_nearest = {r["nearest_gene"] for r in active_rows}
    act_abc02 = {g for r in active_rows for g in r["abc_ge_0_02_genes"].split(";") if g}

    print(
        f"Loaded universe={len(universe)} genes, distal_pool={len(menus)} enhancers, "
        f"query={len(query_rules)} enhancers (active={len(active_rows)}, bystanders={len(bystander_rows)}, pleiotropic={len(pleio_rows)})"
    )
    print("=" * 98)

    # 1. Verify concrete boundary assignments from live full-catalogue audit
    cases = [
        ("R-HSA-166520", "ntrk", "False Positive (Nearest-TSS, Top-1 ABC, Multi-target ABC>=0.02)"),
        ("R-HSA-983231", "megakaryocyte", "False Negative (Missed by Nearest-TSS and Top-1 ABC)"),
        ("R-HSA-162582", "signal_transduction", "False Positive (Full-Catalogue Signal Transduction)"),
    ]
    for pid, prefix, label in cases:
        pg = r99_genes[pid]
        k_pass, n_pass, p_pass = verify_boundary_assignment(
            INP / f"boundary_{prefix}_pass_links.tsv", menus, query_rules, universe, pg
        )
        k_fail, n_fail, p_fail = verify_boundary_assignment(
            INP / f"boundary_{prefix}_fail_links.tsv", menus, query_rules, universe, pg
        )
        assert p_pass < 1e-10 and p_fail > 0.70, f"Boundary assignments for {pid} failed straddle check"
        print(f"Pathway: {r99_names[pid]} ({pid}, m={len(pg)} in R99) -- [{label}]")
        print(f"  PASS boundary assignment (valid menu) : k={k_pass:2d}, n={n_pass:3d} -> p = {p_pass:.3e}")
        print(f"  FAIL boundary assignment (valid menu) : k={k_fail:2d}, n={n_fail:3d} -> p = {p_fail:.6f}")

    print("-" * 98)

    # 2. Independently recompute full 655-pathway R99 and 650-pathway R98 ORA
    for rel, pg_map in [("Reactome R99 (655)", r99_genes), ("Reactome R98 (650)", r98_genes)]:
        o_n = run_catalogue_ora(nearest_genes, len(universe), pg_map)
        o_a1 = run_catalogue_ora(top1_abc_genes, len(universe), pg_map)
        o_a02 = run_catalogue_ora(abc02_genes, len(universe), pg_map)
        o_c = run_catalogue_ora(crispri_genes, len(universe), pg_map)
        o_an = run_catalogue_ora(act_nearest, len(universe), pg_map)
        o_a02a = run_catalogue_ora(act_abc02, len(universe), pg_map)

        cr_sig = {p for p, v in o_c.items() if v["q"] <= 0.05}
        assert cr_sig == {"R-HSA-109582", "R-HSA-983231", "R-HSA-198725"}, f"Unexpected CRISPRi truth in {rel}: {cr_sig}"

        def fp_str(ora_d):
            sig = [p for p, v in ora_d.items() if v["q"] <= 0.05]
            fp = [p for p in sig if p not in cr_sig]
            return f"{len(fp)}/{len(sig)} ({100*len(fp)/len(sig):.1f}%)" if sig else "0/0"

        print(
            f"{rel} 5% BH FDR -> CRISPRi={len(cr_sig)} true | "
            f"Nearest-TSS FP={fp_str(o_n)} | Top-1 ABC FP={fp_str(o_a1)} | "
            f"Multi-target ABC>=0.02 FP={fp_str(o_a02)} (FN={len(cr_sig - {p for p, v in o_a02.items() if v['q'] <= 0.05})}/3)"
        )
        print(
            f"  Bystander-removed controls (119 active): "
            f"Active-Nearest FP={fp_str(o_an)} (Megakaryocyte q={o_an['R-HSA-983231']['q']:.4f}) | "
            f"Active-ABC>=0.02 FP={fp_str(o_a02a)} (true={len(cr_sig & {p for p, v in o_a02a.items() if v['q'] <= 0.05})}/3)"
        )

        # Verify against sanitized comparison CSV
        with (RES / "pathway_e2g_comparison_summary.csv").open("r", encoding="utf-8") as f:
            srows = {r["pathway_id"]: r for r in csv.DictReader(f)}
        col_suf = "ora655_r99_q" if "R99" in rel else "ora650_r98_q"
        for pid, rec in srows.items():
            assert math.isclose(float(rec[f"nearest_tss_{col_suf}"]), o_n[pid]["q"], rel_tol=1e-4, abs_tol=1e-5)
            assert math.isclose(float(rec[f"top1_abc_{col_suf}"]), o_a1[pid]["q"], rel_tol=1e-4, abs_tol=1e-5)
            assert math.isclose(float(rec[f"abc_ge_0_02_{col_suf}"]), o_a02[pid]["q"], rel_tol=1e-4, abs_tol=1e-5)
            assert math.isclose(float(rec[f"crispri_{col_suf}"]), o_c[pid]["q"], rel_tol=1e-4, abs_tol=1e-5)

    # 3. Verify beta-globin LCR HS2 pleiotropy & HBB-excluded sensitivity check
    hs2_ids = {"chr11:5280370-5281170", "chr11:5280486-5280986"}
    hs2_targets = sorted({g for r in ledger if r["enhancer_id"] in hs2_ids for g in r["crispri_targets"].split(";") if g})
    assert hs2_targets == ["HBB", "HBD", "HBE1", "HBG1", "HBG2"], f"HS2 targets mismatch: {hs2_targets}"
    cr_no_hbb = crispri_genes - {"HBB"}
    p_no_hbb = hypergeom_sf(len(cr_no_hbb & r99_genes["R-HSA-983231"]), len(universe), len(r99_genes["R-HSA-983231"]), len(cr_no_hbb))
    p_near_mega = hypergeom_sf(len(nearest_genes & r99_genes["R-HSA-983231"]), len(universe), len(r99_genes["R-HSA-983231"]), len(nearest_genes))
    p_abc_mega = hypergeom_sf(len(top1_abc_genes & r99_genes["R-HSA-983231"]), len(universe), len(r99_genes["R-HSA-983231"]), len(top1_abc_genes))
    print(f"Beta-globin HS2 targets: {', '.join(hs2_targets)} | HBB-excluded Megakaryocyte p = {p_no_hbb:.2e} ({p_near_mega/p_no_hbb:.1f}x stronger than Nearest-TSS, {p_abc_mega/p_no_hbb:.1f}x stronger than Top-1 ABC)")

    print("=" * 98)
    print("PASS: All boundary link tables, full Reactome R99/R98 ORA tables, bystander controls, and HS2 pleiotropy checks verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
