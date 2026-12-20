#!/usr/bin/env python3
"""
Standalone Zero-Lixiviant Verifier: Identifier Mapping Enrichment Flips

Independently recomputes from frozen public inputs (inputs/universe.tsv,
inputs/query.tsv, inputs/mapping.tsv, inputs/pathways.gmt) using ONLY the
Python 3 standard library:
  1. Exact SHA-256 input verification & candidate-collision audit across all
     3,811 selected DEGs (3,145,728 legal one-symbol-per-feature assignments).
  2. Standard one-sided hypergeometric + BH FDR across all 1,564 Reactome 98
     pathways for A->Z, Z->A, uncollapsed (bitr-style), canonical, and 4-row
     curated mappings (verifying the 6 A->Z vs Z->A flips + hidden 7th flip
     R-HSA-163685 Integration of energy metabolism).
  3. Exact exhaustive evaluation across all 64 pathway-distinct worlds
     (mathematically lossless equivalence to all 3,145,728 legal mappings)
     under both BH 5% and BY 5% FDR, including:
       - Exact BH 5% split: 145 Included, 7 Reversible, 1,412 Excluded
       - Non-local cross-pathway BH rank coupling on R-HSA-114604 (GPVI)
       - Exact 4-row curation settlement (152 Included, 0 Reversible, 1,412 Excluded
         across all 196,608 remaining mappings)
       - Exact BY 5% split: 68 Included, 1 Reversible (R-HSA-112314), 1,495 Excluded
  4. Narrowed GMT-annotated background parity check matching
     clusterProfiler::enricher() (N = 7,642 symbols, M = 1,552 non-zero-overlap
     pathways: 79 A->Z vs 82 Z->A, 3 flips).

Usage:
  python verify_mapping_flips.py [inputs_dir]
"""

from __future__ import annotations

import csv
import hashlib
import itertools
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

EXPECTED_SHA256 = {
    "universe.tsv": "bf028a2b5349a03656fceded98cb51b20839a124634efb16c676a7a1245424ee",
    "query.tsv": "706adbacdfa15f637ddc839186157f9e575de9ffe83cb97d5e8b1c2cb311d9ea",
    "mapping.tsv": "21b3ff9302fbf0b260616165ff86adb1bff78813d409e89e5243cc313f19ccaa",
    "pathways.gmt": "7922d45ffdb92353e17c7c7f0913b5a940c2d91d960806b7ecb49033483bb572",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hypergeom_upper_tail(k: int, n_bg: int, m_term: int, n_query: int, log_denom: float) -> float:
    """Exact one-sided upper-tail hypergeometric P(X >= k) using log-gamma + stable summation."""
    if k <= 0:
        return 1.0
    hi = min(m_term, n_query)
    if k > hi:
        return 0.0
    lo_possible = max(0, m_term + n_query - n_bg)
    if k <= lo_possible:
        return 1.0
    # Compute log PMF at x = k, then sum exact ratio recurrence up to hi.
    lg = math.lgamma
    log_pk = (
        lg(m_term + 1) - lg(k + 1) - lg(m_term - k + 1)
        + lg(n_bg - m_term + 1) - lg(n_query - k + 1) - lg(n_bg - m_term - n_query + k + 1)
        - log_denom
    )
    term = math.exp(log_pk)
    total = term
    for x in range(k, hi):
        term *= (m_term - x) * (n_query - x) / ((x + 1) * (n_bg - m_term - n_query + x + 1))
        total += term
        if term < total * 1e-16:
            break
    return min(1.0, max(0.0, total))


def bh_adjust(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    out = [0.0] * m
    running = 1.0
    for rank_idx in range(m - 1, -1, -1):
        i = order[rank_idx]
        running = min(running, pvals[i] * m / (rank_idx + 1))
        out[i] = running
    return out


def by_adjust(bh_vals: list[float]) -> list[float]:
    m = len(bh_vals)
    h_m = sum(1.0 / i for i in range(1, m + 1))
    return [min(1.0, v * h_m) for v in bh_vals]


def pick_canonical(syms: list[str]) -> str:
    def badness(s: str) -> int:
        if s.startswith("LOC"):
            return 3
        if any(tag in s for tag in ("-AS", "-IT", "-OT", "-DT")):
            return 2
        if "-" in s:
            return 1
        return 0
    return sorted(syms, key=lambda s: (badness(s), s))[0]


def main() -> int:
    t0 = time.perf_counter()
    inputs_dir = Path(sys.argv[1]) if len(sys.argv) >= 2 else Path(__file__).resolve().parent / "inputs"
    for fname, expected in EXPECTED_SHA256.items():
        fpath = inputs_dir / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Missing required input file: {fpath}")
        observed = sha256_file(fpath)
        assert observed == expected, f"SHA-256 mismatch on {fname}: {observed} != {expected}"

    universe = [ln.strip() for ln in (inputs_dir / "universe.tsv").read_text(encoding="utf-8").splitlines()[1:] if ln.strip()]
    univ_set = set(universe)
    n_bg = len(universe)

    q_sel: dict[str, int] = {}
    with open(inputs_dir / "query.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            q_sel[r["source_id"]] = int(r["selected"])

    s2e: dict[str, list[str]] = defaultdict(list)
    with open(inputs_dir / "mapping.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s2e[r["source_id"]].append(r["entity_id"])
    for sid in s2e:
        s2e[sid] = sorted(set(s2e[sid]))

    degs = sorted(sid for sid, sel in q_sel.items() if sel == 1)
    ambig_degs = [sid for sid in degs if len(s2e[sid]) > 1]
    n_worlds = 1
    for sid in ambig_degs:
        n_worlds *= len(s2e[sid])

    # Prove zero candidate collisions across all 3,811 selected DEGs
    all_deg_cands = [e for sid in degs for e in s2e[sid]]
    assert len(all_deg_cands) == len(set(all_deg_cands)), "Unexpected collision among selected DEG candidates"

    terms: list[tuple[str, str, set[str], int]] = []
    for ln in (inputs_dir / "pathways.gmt").read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        parts = ln.split("\t")
        bg_genes = set(parts[2:]) & univ_set
        terms.append((parts[0], parts[1], bg_genes, len(bg_genes)))
    m_terms = len(terms)
    term_idx = {t[0]: i for i, t in enumerate(terms)}
    all_gmt_genes = set().union(*(t[2] for t in terms))

    assert len(q_sel) == 13919 and n_bg == 14001 and len(degs) == 3811
    assert len(ambig_degs) == 21 and n_worlds == 3145728 and m_terms == 1564

    # Evaluate standard mappings: A->Z, Z->A, uncollapsed, canonical, 4-row curated off A->Z
    s_az = {s2e[sid][0] for sid in degs}
    s_za = {s2e[sid][-1] for sid in degs}
    s_un = {e for sid in degs for e in s2e[sid]}
    s_canon = {pick_canonical(s2e[sid]) for sid in degs}

    curated_4 = {
        "ENSG00000182621": "PLCB1",
        "ENSG00000151067": "CACNA1C",
        "ENSG00000159216": "RUNX1",
        "ENSG00000197943": "PLCG2",
    }
    s_cur4_az = {curated_4.get(sid, s2e[sid][0]) for sid in degs}

    def eval_ora(s_set: set[str], bg_n: int, term_list: list[tuple[str, str, set[str], int]]):
        n_q = len(s_set)
        lg = math.lgamma
        log_denom = lg(bg_n + 1) - lg(n_q + 1) - lg(bg_n - n_q + 1)
        cache: dict[tuple[int, int], float] = {}
        ks = []
        raw_p = []
        for _, _, bg_g, sz in term_list:
            k = len(bg_g & s_set)
            ks.append(k)
            key = (k, sz)
            if key not in cache:
                cache[key] = hypergeom_upper_tail(k, bg_n, sz, n_q, log_denom)
            raw_p.append(cache[key])
        bh = bh_adjust(raw_p)
        by = by_adjust(bh)
        return ks, raw_p, bh, by

    k_az, p_az, bh_az, by_az = eval_ora(s_az, n_bg, terms)
    k_za, p_za, bh_za, by_za = eval_ora(s_za, n_bg, terms)
    k_un, _, bh_un, _ = eval_ora(s_un, n_bg, terms)
    k_ca, _, bh_ca, by_ca = eval_ora(s_canon, n_bg, terms)
    k_c4, _, bh_c4, _ = eval_ora(s_cur4_az, n_bg, terms)

    n_az = sum(x <= 0.05 for x in bh_az)
    n_za = sum(x <= 0.05 for x in bh_za)
    n_un = sum(x <= 0.05 for x in bh_un)
    n_ca = sum(x <= 0.05 for x in bh_ca)
    n_c4 = sum(x <= 0.05 for x in bh_c4)
    flips_az_za = sorted(terms[i][0] for i in range(m_terms) if (bh_az[i] <= 0.05) != (bh_za[i] <= 0.05))

    assert (n_az, n_za, len(s_un), n_un, n_ca, n_c4) == (145, 151, 3833, 151, 152, 152)
    assert flips_az_za == [
        "R-HSA-112043", "R-HSA-114604", "R-HSA-4086398",
        "R-HSA-451326", "R-HSA-8934593", "R-HSA-9006335",
    ]

    i_ener = term_idx["R-HSA-163685"]
    assert bh_az[i_ener] > 0.05 and bh_za[i_ener] > 0.05 and bh_ca[i_ener] <= 0.05 and bh_c4[i_ener] <= 0.05

    # Exact lossless reduction: only 6 of 21 ambiguous DEGs touch >=1 Reactome pathway -> 64 distinct worlds
    touching = [sid for sid in ambig_degs if any(e in all_gmt_genes for e in s2e[sid])]
    non_touching = [sid for sid in ambig_degs if sid not in touching]
    assert len(touching) == 6 and len(non_touching) == 15

    fixed_s = {s2e[sid][0] for sid in degs if len(s2e[sid]) == 1}
    base_k = [len(t[2] & fixed_s) for t in terms]
    m_vec = [t[3] for t in terms]
    cand_terms = {e: [i for i, t in enumerate(terms) if e in t[2]] for sid in touching for e in s2e[sid]}

    lg = math.lgamma
    log_denom_fixed = lg(n_bg + 1) - lg(len(degs) + 1) - lg(n_bg - len(degs) + 1)
    sf_cache: dict[tuple[int, int], float] = {}

    def hsf(k: int, sz: int) -> float:
        key = (k, sz)
        if key not in sf_cache:
            sf_cache[key] = hypergeom_upper_tail(k, n_bg, sz, len(degs), log_denom_fixed)
        return sf_cache[key]

    bh_pass_cnt = [0] * m_terms
    by_pass_cnt = [0] * m_terms
    bh_min = [1.0] * m_terms
    bh_max = [0.0] * m_terms
    by_min = [1.0] * m_terms
    by_max = [0.0] * m_terms

    # Track 4-row curated residual worlds (4 worlds over {MCL1, OMG} = 196,608 full mappings)
    cur4_bh_pass_cnt = [0] * m_terms
    cur4_worlds = 0

    # Track R-HSA-114604 (GPVI) with PLCG2 pinned
    i_gpvi = term_idx["R-HSA-114604"]
    gpvi_fail_with_plcg2 = 0
    gpvi_max_bh_with_plcg2 = 0.0

    for choice in itertools.product(*(s2e[sid] for sid in touching)):
        cmap = dict(zip(touching, choice))
        k = list(base_k)
        for e in choice:
            for ti in cand_terms[e]:
                k[ti] += 1
        pvals = [hsf(k[i], m_vec[i]) for i in range(m_terms)]
        bh = bh_adjust(pvals)
        by = by_adjust(bh)

        is_cur4 = all(cmap[sid] == sym for sid, sym in curated_4.items())
        if is_cur4:
            cur4_worlds += 1

        if cmap["ENSG00000197943"] == "PLCG2":
            if bh[i_gpvi] > 0.05:
                gpvi_fail_with_plcg2 += 1
            gpvi_max_bh_with_plcg2 = max(gpvi_max_bh_with_plcg2, bh[i_gpvi])

        for i in range(m_terms):
            if bh[i] < bh_min[i]:
                bh_min[i] = bh[i]
            if bh[i] > bh_max[i]:
                bh_max[i] = bh[i]
            if by[i] < by_min[i]:
                by_min[i] = by[i]
            if by[i] > by_max[i]:
                by_max[i] = by[i]
            if bh[i] <= 0.05:
                bh_pass_cnt[i] += 1
                if is_cur4:
                    cur4_bh_pass_cnt[i] += 1
            if by[i] <= 0.05:
                by_pass_cnt[i] += 1

    bh_inc = sum(c == 64 for c in bh_pass_cnt)
    bh_rev = sorted(terms[i][0] for i, c in enumerate(bh_pass_cnt) if 0 < c < 64)
    bh_exc = sum(c == 0 for c in bh_pass_cnt)
    assert (bh_inc, len(bh_rev), bh_exc) == (145, 7, 1412)
    assert bh_rev == [
        "R-HSA-112043", "R-HSA-114604", "R-HSA-163685",
        "R-HSA-4086398", "R-HSA-451326", "R-HSA-8934593", "R-HSA-9006335",
    ]

    # Verify 4-row curation settlement across all remaining 196,608 mappings
    assert cur4_worlds == 4
    cur4_inc = sum(c == cur4_worlds for c in cur4_bh_pass_cnt)
    cur4_rev = sum(0 < c < cur4_worlds for c in cur4_bh_pass_cnt)
    cur4_exc = sum(c == 0 for c in cur4_bh_pass_cnt)
    assert (cur4_inc, cur4_rev, cur4_exc) == (152, 0, 1412)

    # Verify non-local BH coupling on R-HSA-114604 (fails 8/32 PLCG2-pinned worlds)
    assert gpvi_fail_with_plcg2 == 8 and gpvi_max_bh_with_plcg2 > 0.05

    # Verify exact BY 5% split across all 3,145,728 mappings
    by_inc = sum(c == 64 for c in by_pass_cnt)
    by_rev = sorted(terms[i][0] for i, c in enumerate(by_pass_cnt) if 0 < c < 64)
    by_exc = sum(c == 0 for c in by_pass_cnt)
    assert (by_inc, by_rev, by_exc) == (68, ["R-HSA-112314"], 1495)

    # Verify clusterProfiler::enricher()-equivalent narrowed background (7,642 GMT-annotated symbols; non-zero overlap terms)
    cp_univ = univ_set & all_gmt_genes
    assert len(cp_univ) == 7642
    def eval_cp(s_set: set[str]) -> set[str]:
        s_in = s_set & cp_univ
        active_terms = [t for t in terms if len(t[2] & s_in) > 0]
        _, _, bh_cp, _ = eval_ora(s_in, len(cp_univ), active_terms)
        return {active_terms[i][0] for i, qv in enumerate(bh_cp) if qv <= 0.05}

    cp_az_sig = eval_cp(s_az)
    cp_za_sig = eval_cp(s_za)
    cp_flips = sorted(cp_az_sig ^ cp_za_sig)
    assert (len(cp_az_sig), len(cp_za_sig), cp_flips) == (79, 82, ["R-HSA-112314", "R-HSA-9662851", "R-HSA-9664433"])

    elapsed = time.perf_counter() - t0
    i_ca2 = term_idx["R-HSA-4086398"]
    i_neuro = term_idx["R-HSA-112314"]
    print(f"VERIFIED inputs SHA-256 (4/4) | N={n_bg} | DEGs={len(degs)} ({len(ambig_degs)} ambiguous, {n_worlds:,} mappings; 0 collisions)")
    print(f"VERIFIED BH 5% (M={m_terms}): A->Z={n_az} | Z->A={n_za} (6 flips) | Uncollapsed={n_un} (|S|={len(s_un)}) | Canon={n_ca} | Exact 3.15M space: {bh_inc} Included, {len(bh_rev)} Reversible, {bh_exc} Excluded")
    print(f"VERIFIED R-HSA-4086398 (Ca2+): A->Z={bh_az[i_ca2]:.5f} FAIL vs Z->A={bh_za[i_ca2]:.5f} PASS | Exact BH range=[{bh_min[i_ca2]:.5f}, {bh_max[i_ca2]:.5f}]")
    print(f"VERIFIED R-HSA-163685 (Energy): A->Z={bh_az[i_ener]:.5f} FAIL & Z->A={bh_za[i_ener]:.5f} FAIL vs Canon={bh_ca[i_ener]:.5f} PASS (4-row={bh_c4[i_ener]:.5f}) | Exact BH range=[{bh_min[i_ener]:.5f}, {bh_max[i_ener]:.5f}]")
    print(f"VERIFIED R-HSA-114604 (GPVI) cross-pathway BH coupling: fails {gpvi_fail_with_plcg2}/32 worlds even with PLCG2 pinned (max BH={gpvi_max_bh_with_plcg2:.5f}); 4-row curation -> {cur4_inc} Included, {cur4_rev} Open, {cur4_exc} Excluded")
    print(f"VERIFIED BY 5% (M={m_terms}): {by_inc} Included, {len(by_rev)} Reversible (R-HSA-112314 exact BY=[{by_min[i_neuro]:.5f}, {by_max[i_neuro]:.5f}]), {by_exc} Excluded | clusterProfiler-equiv (N=7642): {len(cp_az_sig)} vs {len(cp_za_sig)} ({len(cp_flips)} flips)")
    print(f"ALL ASSERTIONS PASSED in {elapsed:.2f}s (exit 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
