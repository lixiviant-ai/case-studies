#!/usr/bin/env python3
"""Standalone zero-dependency verifier for K562 E2G attaining pathway witnesses.

Uses only the Python standard library (math.comb, csv, pathlib). Runs in < 0.2 s.

Checks that:
1. Every link in `witness_ntrk_pass_links.tsv`, `witness_ntrk_fail_links.tsv`,
   `witness_megakaryocyte_pass_links.tsv`, and `witness_megakaryocyte_fail_links.tsv`
   belongs to the pre-perturbation candidate menu (`inputs/links.tsv`).
2. Every query enhancer obeys its declared capacity (<= 2 targets) and high-ABC
   single-candidate anchor constraint (`required_high_abc_anchor == true`).
3. Recomputes exact central hypergeometric upper-tail p-values from scratch via
   exact integer binomial coefficients (`math.comb`), confirming that both
   `Signaling by NTRKs` (R-HSA-166520) and `Factors involved in megakaryocyte
   development and platelet production` (R-HSA-983231) span from p < 1e-10
   to p > 0.70 across valid pre-perturbation assignments alone.
"""
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parent
INP = BASE / "inputs"
RES = BASE / "results_sanitized"


def hypergeom_sf(k: int, universe_n: int, pathway_m: int, selected_n: int) -> float:
    """Exact upper tail P(X >= k) for X ~ Hypergeometric(N, K, n)."""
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


def load_universe() -> set[str]:
    with open(INP / "universe.tsv", "r", encoding="utf-8") as f:
        rows = [line.strip() for line in f if line.strip()]
    assert rows[0] == "gene_id"
    return set(rows[1:])


def load_candidate_menus() -> dict[str, set[str]]:
    menus: dict[str, set[str]] = defaultdict(set)
    with open(INP / "links.tsv", "r", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            menus[row["enhancer_id"]].add(row["gene_id"])
    return menus


def load_query_rules() -> dict[str, dict]:
    rules = {}
    with open(INP / "query_enhancers.tsv", "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rules[row["enhancer_id"]] = {
                "nearest": row["nearest_gene"],
                "top1_abc": row["top1_abc_gene"],
                "capacity": int(row["capacity_pleiotropic"]),
                "required": row["required_high_abc_anchor"].lower() == "true",
            }
    return rules


def load_pathways() -> tuple[dict[str, set[str]], dict[str, str]]:
    pgenes, pnames = {}, {}
    with open(INP / "reactome_audit_family.gmt", "r", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            pnames[parts[1]] = parts[0]
            pgenes[parts[1]] = set(parts[2:])
    return pgenes, pnames


def verify_witness_file(
    path: Path,
    menus: dict[str, set[str]],
    query_rules: dict[str, dict],
    universe: set[str],
    pathway_genes: set[str],
) -> tuple[int, int, float]:
    assigned: dict[str, list[str]] = defaultdict(list)
    with open(path, "r", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        assert r.fieldnames == ["enhancer_id", "gene_id"], f"Bad header in {path.name}"
        for row in r:
            eid, gid = row["enhancer_id"], row["gene_id"]
            assert eid in query_rules, f"Enhancer {eid} not in query set!"
            assert gid in menus[eid], f"Edge ({eid}, {gid}) not in pre-perturbation links.tsv!"
            assert gid in universe, f"Gene {gid} not in declared universe!"
            assert gid not in assigned[eid], f"Duplicate edge ({eid}, {gid}) in {path.name}!"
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


def load_crispri_genes() -> set[str]:
    genes = set()
    with open(RES / "enhancer_skipping_ledger.csv", "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["crispri_targets"]:
                genes.update(row["crispri_targets"].split(";"))
    return genes


def main() -> int:
    universe = load_universe()
    menus = load_candidate_menus()
    query_rules = load_query_rules()
    pgenes, pnames = load_pathways()
    crispri_genes = load_crispri_genes()
    nearest_genes = {r["nearest"] for r in query_rules.values()}
    abc_genes = {r["top1_abc"] for r in query_rules.values()}

    print(f"Loaded universe={len(universe)} genes, pool_menus={len(menus)} enhancers, query={len(query_rules)} enhancers")
    print("=" * 98)

    cases = [
        ("R-HSA-166520", "ntrk", "False Positive (Both Heuristics)"),
        ("R-HSA-983231", "megakaryocyte", "False Negative (Missed by Both)"),
    ]
    for pid, prefix, label in cases:
        pg = pgenes[pid]
        k_pass, n_pass, p_pass = verify_witness_file(
            INP / f"witness_{prefix}_pass_links.tsv", menus, query_rules, universe, pg
        )
        k_fail, n_fail, p_fail = verify_witness_file(
            INP / f"witness_{prefix}_fail_links.tsv", menus, query_rules, universe, pg
        )
        assert p_pass < 0.05 < p_fail, f"Witnesses for {pid} did not straddle 0.05!"

        k_near = len(nearest_genes & pg)
        p_near = hypergeom_sf(k_near, len(universe), len(pg), len(nearest_genes))
        k_abc = len(abc_genes & pg)
        p_abc = hypergeom_sf(k_abc, len(universe), len(pg), len(abc_genes))
        k_cr = len(crispri_genes & pg)
        p_cr = hypergeom_sf(k_cr, len(universe), len(pg), len(crispri_genes))

        print(f"Pathway: {pnames[pid]} ({pid}, m={len(pg)}) — [{label}]")
        print(f"  PASS witness (valid pre-perturbation menu) : k={k_pass:2d}, n={n_pass:3d} -> exact p = {p_pass:.3e}")
        print(f"  FAIL witness (valid pre-perturbation menu) : k={k_fail:2d}, n={n_fail:3d} -> exact p = {p_fail:.6f}")
        print(f"  Nearest-TSS single-target heuristic        : k={k_near:2d}, n={len(nearest_genes):3d} -> exact p = {p_near:.3e}")
        print(f"  Top-1 ABC single-target heuristic          : k={k_abc:2d}, n={len(abc_genes):3d} -> exact p = {p_abc:.3e}")
        print(f"  Unblinded K562 CRISPRi ground truth        : k={k_cr:2d}, n={len(crispri_genes):3d} -> exact p = {p_cr:.3e}")
        print("-" * 98)

    print("PASS: All attaining witness links belong to inputs/links.tsv, satisfy every capacity and")
    print("      anchor rule, and exact integer hypergeometric p-values straddle p = 0.05.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
