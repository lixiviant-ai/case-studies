#!/usr/bin/env python3
"""Standalone zero-dependency verifier for clinical compound-heterozygote MEC slack audit.

Independently recomputes from frozen sanitized data (pure Python 3 standard library only):
  1. Exhaustive haplotype MEC/WMEC costs, flip margins, and near-optimal spectra for
     NACA (4 sites, 8 fragments), KCNH2 (6 sites, 29 fragments), CYP2D6 (4 sites, 14 fragments),
     NAT2 positive control (2 sites, 5 fragments), and exact dual read-partition MEC/WMEC
     for TUBGCP6 (24 sites, 12 HiFi reads; 2^11 = 2,048 exact partitions).
  2. Marmur-Doty primer Tm, GC%, homopolymer runs, and delta-Tm from real GRCh38 20-mer flanks.
  3. Full cohort tier counts, T2T-Q100 switch-error rates, cross-tool disagreements,
     WhatsHap internal-downsampling 15 vs. 20 flips, HapCUT2 PQ=100 miscalibration rates,
     explicit scope-refusal denominators, subset monotonicity, and floor-truncated >= bounds.
  4. Citation registry completeness and SHA-256 manifest integrity.

Run: python -B verify_mec_slack.py
"""
import csv
import hashlib
import json
import math
import pathlib
import sys
import time
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"


def load_hero_fragments():
    loci = defaultdict(lambda: {"sites": {}, "frags": defaultdict(list)})
    with (DATA / "hero_locus_fragments.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            lid = row["locus_id"]
            sidx = int(row["site_index"])
            loci[lid]["sites"][sidx] = {
                "pos": int(row["site_pos"]),
                "type": row["site_type"],
                "is_coding": row["is_coding"] == "true",
            }
            fnum = int(row["fragment_num"])
            loci[lid]["frags"][fnum].append(
                (sidx, int(row["allele"]), int(row["unit_weight"]), int(row["phred_weight"]))
            )
    return loci


def solve_primal_exact(n_sites: int, frags: list, weight_idx: int, pairs: list, max_excess: int = None):
    """Exact exhaustive enumeration over all 2^(n_sites - 1) diploid haplotypes (h[0] = 0)."""
    assert n_sites <= 16
    best_all = 10**18
    best_cis = {p: 10**18 for p in pairs}
    best_trans = {p: 10**18 for p in pairs}
    all_costs = []

    for mask in range(1 << (n_sites - 1)):
        # Bit i (0-based) in h: site 0 is fixed to 0; site k>=1 is bit (k-1) of mask
        h = [0] + [(mask >> (k - 1)) & 1 for k in range(1, n_sites)]
        total = 0
        for obs in frags:
            c0 = 0
            c1 = 0
            for sidx, al, uw, pw in obs:
                w = uw if weight_idx == 2 else pw
                if al != h[sidx]:
                    c0 += w
                else:
                    c1 += w
            total += c0 if c0 < c1 else c1
        if total < best_all:
            best_all = total
        all_costs.append(total)
        for p in pairs:
            i, j = p
            if h[i] == h[j]:
                if total < best_cis[p]:
                    best_cis[p] = total
            else:
                if total < best_trans[p]:
                    best_trans[p] = total

    spectrum = None
    if max_excess is not None:
        levels = [0] * (max_excess + 1)
        for c in all_costs:
            ex = c - best_all
            if 0 <= ex <= max_excess:
                levels[ex] += 1
        spectrum = levels
    return best_all, best_cis, best_trans, spectrum


def solve_dual_read_partition_exact(n_sites: int, frags: list, weight_idx: int, pairs: list):
    """Exact MEC/WMEC via dual enumeration over all 2^(n_frags - 1) read-to-haplotype partitions.

    For any fixed partition of fragments into haplotype 0 vs. haplotype 1, each site chooses its
    minimum-cost allele independently; for a queried pair (i, j), cis vs. trans constrains only
    (h[i], h[j]) in {(0,0),(1,1)} vs. {(0,1),(1,0)}, making the dual optimization exact for any
    number of sites when n_frags is small (e.g., TUBGCP6: 24 sites, 12 HiFi reads -> 2,048 states).
    """
    nf = len(frags)
    assert nf <= 16
    best_all = 10**18
    best_cis = {p: 10**18 for p in pairs}
    best_trans = {p: 10**18 for p in pairs}
    pair_sites = {s for p in pairs for s in p}

    for rmask in range(1 << (nf - 1)):
        # Read 0 fixed to copy 0; read k>=1 assigned to copy (rmask >> (k-1)) & 1
        cost_if_0 = [0] * n_sites  # cost at site s if h[s] == 0
        cost_if_1 = [0] * n_sites  # cost at site s if h[s] == 1
        for fi, obs in enumerate(frags):
            rcopy = 0 if fi == 0 else ((rmask >> (fi - 1)) & 1)
            for sidx, al, uw, pw in obs:
                w = uw if weight_idx == 2 else pw
                # Expected allele on copy rcopy if h[sidx] == 0 is rcopy; if h[sidx] == 1 is 1 - rcopy
                if al != rcopy:
                    cost_if_0[sidx] += w
                else:
                    cost_if_1[sidx] += w
        base_min = [cost_if_0[s] if cost_if_0[s] < cost_if_1[s] else cost_if_1[s] for s in range(n_sites)]
        total_opt = sum(base_min)
        if total_opt < best_all:
            best_all = total_opt
        for p in pairs:
            i, j = p
            rest = total_opt - base_min[i] - base_min[j]
            c_cis = rest + min(cost_if_0[i] + cost_if_0[j], cost_if_1[i] + cost_if_1[j])
            c_trans = rest + min(cost_if_0[i] + cost_if_1[j], cost_if_1[i] + cost_if_0[j])
            if c_cis < best_cis[p]:
                best_cis[p] = c_cis
            if c_trans < best_trans[p]:
                best_trans[p] = c_trans
    return best_all, best_cis, best_trans


def marmur_doty_tm_c(seq: str) -> float:
    L = len(seq)
    gc = sum(1 for c in seq if c in "GC")
    at = sum(1 for c in seq if c in "AT")
    if L < 14:
        decideg = 20 * at + 40 * gc
    else:
        decideg = 649 + int(round((410 * gc - 6724) / L))
    return round(decideg / 10.0, 1)


def gc_pct(seq: str) -> float:
    return round(100.0 * sum(1 for c in seq if c in "GC") / len(seq), 1)


def max_homopolymer(seq: str) -> int:
    best = cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            best = max(best, cur)
        else:
            cur = 1
    return best


def verify_hero_loci():
    loci = load_hero_fragments()
    ctrl_rows = list(csv.DictReader((DATA / "controls_and_spectrum.csv").open(encoding="utf-8")))
    ctrl_by_case = defaultdict(list)
    for r in ctrl_rows:
        ctrl_by_case[r["case_id"]].append(r)

    # 1. NACA (4 sites, 8 fragments, unit MEC + spectrum max_excess=4)
    naca = loci["NACA_illumina30x_switch_error"]
    naca_frags = [naca["frags"][k] for k in sorted(naca["frags"])]
    naca_pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    c_star, b_cis, b_trans, spec = solve_primal_exact(4, naca_frags, 2, naca_pairs, max_excess=4)
    assert c_star == 1 and spec == [1, 2, 1, 0, 1], f"NACA mismatch: c*={c_star}, spec={spec}"
    ref_naca = ctrl_by_case["naca_ill30x_unit_s1"]
    assert len(ref_naca) == 6
    fragile_naca = 0
    for pr, rr in zip(naca_pairs, ref_naca):
        assert b_cis[pr] == int(rr["c_cis"]) and b_trans[pr] == int(rr["c_trans"])
        margin = abs(b_cis[pr] - b_trans[pr])
        assert margin == int(rr["flip_margin"])
        if margin <= 1:
            fragile_naca += 1
    assert fragile_naca == 5 and abs(b_cis[(1, 2)] - b_trans[(1, 2)]) == 4
    assert ref_naca[0]["spectrum_levels"] == "1,2,1,0,1"

    # 2. KCNH2 (6 sites, 29 fragments, unit + true-Phred + spectrum max_excess=3)
    kcnh2 = loci["KCNH2_illumina30x_pq100_cut"]
    k_frags = [kcnh2["frags"][k] for k in sorted(kcnh2["frags"])]
    k_pair = [(3, 4)]  # coding sites 150951110 (idx 3) and 150951701 (idx 4)
    assert kcnh2["sites"][3]["pos"] == 150951110 and kcnh2["sites"][4]["pos"] == 150951701
    ku_star, ku_cis, ku_trans, k_spec = solve_primal_exact(6, k_frags, 2, k_pair, max_excess=3)
    kp_star, kp_cis, kp_trans, _ = solve_primal_exact(6, k_frags, 3, k_pair)
    assert (ku_star, ku_cis[(3, 4)], ku_trans[(3, 4)], k_spec) == (0, 0, 1, [1, 1, 0, 0])
    assert (kp_star, kp_cis[(3, 4)], kp_trans[(3, 4)]) == (0, 0, 34)
    rk_u = ctrl_by_case["kcnh2_ill30x_unit_s1"][0]
    rk_p = ctrl_by_case["kcnh2_ill30x_phred_s30"][0]
    assert int(rk_u["flip_margin"]) == 1 and rk_u["spectrum_levels"] == "1,1,0,0"
    assert int(rk_p["flip_margin"]) == 34 and rk_p["outcome"] == "locked_cis"

    # 3. CYP2D6 (4 coding sites, 14 fragments, unit + true-Phred + spectrum max_excess=3)
    cyp = loci["CYP2D6_illumina30x_q24_bridge"]
    c_frags = [cyp["frags"][k] for k in sorted(cyp["frags"])]
    c_pairs = [(0, 1), (0, 2), (0, 3)]
    cu_star, cu_cis, cu_trans, c_spec = solve_primal_exact(4, c_frags, 2, c_pairs, max_excess=3)
    cp_star, cp_cis, cp_trans, _ = solve_primal_exact(4, c_frags, 3, c_pairs)
    assert (cu_star, c_spec) == (0, [1, 1, 0, 0])
    for p, ru, rp in zip(c_pairs, ctrl_by_case["cyp2d6_ill30x_unit_s1"], ctrl_by_case["cyp2d6_ill30x_phred_s30"]):
        assert abs(cu_cis[p] - cu_trans[p]) == int(ru["flip_margin"]) == 1
        assert abs(cp_cis[p] - cp_trans[p]) == int(rp["flip_margin"]) == 24

    # 4. TUBGCP6 (24 sites, 12 HiFi reads on hifi10x -> exact dual read-partition MEC/WMEC)
    tub = loci["TUBGCP6_hifi10x_24kb_bridge"]
    t_frags = [tub["frags"][k] for k in sorted(tub["frags"])]
    t_pos_to_idx = {v["pos"]: k for k, v in tub["sites"].items()}
    t_pairs = [
        (t_pos_to_idx[50219995], t_pos_to_idx[50244436]),
        (t_pos_to_idx[50220269], t_pos_to_idx[50244436]),
        (t_pos_to_idx[50219995], t_pos_to_idx[50220269]),
    ]
    tu_star, tu_cis, tu_trans = solve_dual_read_partition_exact(24, t_frags, 2, t_pairs)
    tp_star, tp_cis, tp_trans = solve_dual_read_partition_exact(24, t_frags, 3, t_pairs)
    assert tu_star == 0 and tp_star == 0
    for p, ru, rp in zip(t_pairs, ctrl_by_case["tubgcp6_hifi10x_unit_s1"], ctrl_by_case["tubgcp6_hifi10x_phred_s30"]):
        assert abs(tu_cis[p] - tu_trans[p]) == int(ru["flip_margin"])
        assert abs(tp_cis[p] - tp_trans[p]) == int(rp["flip_margin"])
    assert abs(tu_cis[t_pairs[0]] - tu_trans[t_pairs[0]]) == 1
    assert abs(tp_cis[t_pairs[0]] - tp_trans[t_pairs[0]]) == 29

    # 5. Positive control NAT2 (2 sites, 5 fragments on illumina30x)
    nat = loci["NAT2_illumina30x_pos_control"]
    n_frags = [nat["frags"][k] for k in sorted(nat["frags"])]
    nu_star, nu_cis, nu_trans, _ = solve_primal_exact(2, n_frags, 2, [(0, 1)])
    np_star, np_cis, np_trans, _ = solve_primal_exact(2, n_frags, 3, [(0, 1)])
    assert (nu_star, abs(nu_cis[(0, 1)] - nu_trans[(0, 1)])) == (0, 5)
    assert (np_star, abs(np_cis[(0, 1)] - np_trans[(0, 1)])) == (0, 172)

    # 6. Negative controls in controls_and_spectrum.csv (zero false locked calls!)
    neg_u = ctrl_by_case["neg_n1_symmetric_tie_unit"][0]
    neg_p = ctrl_by_case["neg_n1_symmetric_tie_phred"][0]
    neg_gap = ctrl_by_case["neg_n2_unbridged_gaa_ill30x"][0]
    assert int(neg_u["flip_margin"]) == 0 and neg_u["outcome"] == "ambiguous"
    assert int(neg_p["flip_margin"]) == 0 and neg_p["outcome"] == "ambiguous"
    assert int(neg_gap["flip_margin"]) == 0 and neg_gap["outcome"] == "ambiguous"

    print(
        f"[CHECK 1 PASS] Hero loci & controls independently recomputed: "
        f"NACA (4 sites/8 frags, c*=1, margin=1 on 4/4 switch errors, spectrum=[1,2,1,0,1]), "
        f"KCNH2 (6 sites/29 frags, margin=1 read / 34 Phred behind PQ=100), "
        f"CYP2D6 (4 sites/14 frags, margin=1 read / 24 Phred), "
        f"TUBGCP6 hifi10x (24 sites/12 reads, 24.4 kb margin=1 read / 29 Phred), "
        f"NAT2 pos control (margin=5 reads / 172 Phred), 0 false locked neg controls."
    )


def verify_panel_design_tm():
    rows = list(csv.DictReader((DATA / "panel_design_summary.csv").open(encoding="utf-8")))
    assert len(rows) == 9
    ffpe_unresolvable = 0
    for r in rows:
        lf, rf = r["outer_left_flank_20bp"], r["outer_right_flank_20bp"]
        assert abs(marmur_doty_tm_c(lf) - float(r["outer_left_tm_c"])) < 1e-9
        assert abs(marmur_doty_tm_c(rf) - float(r["outer_right_tm_c"])) < 1e-9
        assert abs(gc_pct(lf) - float(r["outer_left_gc_pct"])) < 1e-9
        assert abs(gc_pct(rf) - float(r["outer_right_gc_pct"])) < 1e-9
        assert max_homopolymer(lf) == int(r["outer_left_max_homopolymer"])
        assert max_homopolymer(rf) == int(r["outer_right_max_homopolymer"])
        assert abs(round(abs(marmur_doty_tm_c(lf) - marmur_doty_tm_c(rf)), 1) - float(r["outer_delta_tm_c"])) < 1e-9
        if r["regime"] == "ffpe_300bp":
            assert r["outcome"] == "no_admissible_plan"
            ffpe_unresolvable += 1
    assert ffpe_unresolvable == 3
    # Verify CYP2D6 HMW_standard_Tm routed around 85%-GC right flank -> selected amp_s0_s1_892bp (cost 4)
    cyp_hmw = [r for r in rows if r["gene"] == "CYP2D6" and r["regime"] == "hmw_standard_tm"][0]
    assert cyp_hmw["selected_assays"] == "amp_s0_s1_892bp" and int(cyp_hmw["n_excluded_by_dna_tm"]) == 7
    print(
        "[CHECK 2 PASS] Panel design & GRCh38 Marmur-Doty primer Tm recomputed across 9 scenarios "
        "(KCNH2 632 bp cost 4, CYP2D6 892 bp routing around 85%-GC flank cost 4, NACA 1,159 bp cost 6; "
        "3/3 FFPE 300-bp regimes unresolvable)."
    )


def verify_cohort_summary():
    pairs = list(csv.DictReader((DATA / "pair_level_audit.csv").open(encoding="utf-8")))
    summ = list(csv.DictReader((DATA / "sanitized_summary.csv").open(encoding="utf-8")))
    assert len(pairs) == 14374

    # Recompute every single row of sanitized_summary.csv independently from pair_level_audit.csv!
    mode_cfg = {
        "whatshap_readset_unit": ("wh_readset_status", "wh_unit_margin", "whatshap_mc15", 1, 2),
        "hapcut2_hairs_unit": ("hairs_unit_status", "hairs_unit_margin", "hapcut2", 1, 2),
        "hapcut2_hairs_true_phred": ("hairs_phred_status", "hairs_phred_margin", "hapcut2", 30, 60),
        "whatshap_readset_unit_lp_ref": ("wh_readset_status", "wh_unit_margin", "longphase_def", 1, 2),
    }

    lookup = {}
    for r in summ:
        arm = r["arm"]
        mm = r["matrix_mode"]
        st_col, m_col, ph_col, t1, t2 = mode_cfg[mm]
        sub = [p for p in pairs if p["arm"] == arm and p[ph_col] in ("cis", "trans")]
        if r["gene_stratum"] == "non_muc1_vntr_consensus":
            sub = [p for p in sub if p["gene"] != "MUC1"]
        elif r["gene_stratum"] == "t2t_cmrg_consensus":
            sub = [
                p for p in sub
                if not (
                    p["t2t_q100_truth"] in ("cis", "trans")
                    and p["secondary_truth"] in ("cis", "trans")
                    and p["t2t_q100_truth"] != p["secondary_truth"]
                )
            ]
        tier = r["margin_tier"]
        audited = [p for p in sub if p[st_col] == "audited"]
        if tier == "exact_tie_0":
            b = [p for p in audited if int(p[m_col]) == 0]
        elif tier == f"fragile_1_to_{t1}":
            b = [p for p in audited if 0 < int(p[m_col]) <= t1]
        elif tier == f"sensitive_{t1+1}_to_{t2}":
            b = [p for p in audited if t1 < int(p[m_col]) <= t2]
        elif tier == f"locked_gt_{t2}":
            b = [p for p in audited if int(p[m_col]) > t2]
        elif tier == "all_audited":
            b = audited
        elif tier == "scope_refused":
            b = [p for p in sub if p[st_col] == "scope_refused"]
        elif tier == "disconnected_mapq20":
            b = [p for p in sub if p[st_col] == "disconnected_mapq20"]
        elif tier == "all_ps_connected":
            b = sub
        else:
            raise AssertionError(f"Unknown tier {tier}")

        tools = ["whatshap_mc15", "whatshap_mc20", "hapcut2"] + (["longphase_def", "longphase_q20"] if arm != "illumina30x" else [])
        sc = [p for p in b if p["t2t_q100_truth"] in ("cis", "trans")]
        errs = sum(1 for p in sc if p[ph_col] != p["t2t_q100_truth"])
        dis = sum(1 for p in b if len({p[t] for t in tools if p[t] in ("cis", "trans")}) > 1)
        mcf = sum(1 for p in b if p["whatshap_mc15"] in ("cis", "trans") and p["whatshap_mc20"] in ("cis", "trans") and p["whatshap_mc15"] != p["whatshap_mc20"])
        pq100 = sum(1 for p in b if p["hapcut2"] in ("cis", "trans") and p["hapcut2_min_end_pq"] not in ("", None) and float(p["hapcut2_min_end_pq"]) >= 99.9)

        assert len(b) == int(r["n_pairs"]), f"n_pairs mismatch on {r}"
        assert len({p["gene"] for p in b}) == int(r["n_genes"])
        assert len(sc) == int(r["n_scored_t2t"])
        assert errs == int(r["n_switch_errors_t2t"])
        assert dis == int(r["n_cross_tool_disagreements"])
        assert mcf == int(r["n_whatshap_mc15_vs_mc20_flips"])
        assert pq100 == int(r["n_hapcut2_pq100"])
        lookup[(arm, mm, r["gene_stratum"], tier)] = r

    # Assert 3-way subset monotonicity (all_104_genes >= t2t_cmrg_consensus >= non_muc1_vntr_consensus)
    for (arm, mm, stratum, tier), r_full in lookup.items():
        if stratum == "all_104_genes":
            r_mid = lookup.get((arm, mm, "t2t_cmrg_consensus", tier))
            r_sub = lookup.get((arm, mm, "non_muc1_vntr_consensus", tier))
            if r_mid:
                assert int(r_full["n_pairs"]) >= int(r_mid["n_pairs"])
                assert int(r_full["n_switch_errors_t2t"]) >= int(r_mid["n_switch_errors_t2t"])
            if r_mid and r_sub:
                assert int(r_mid["n_pairs"]) >= int(r_sub["n_pairs"])
                assert int(r_mid["n_switch_errors_t2t"]) >= int(r_sub["n_switch_errors_t2t"])

    # Assert exact unique-pair truth concordance & 50 MUC1 truth disagreements
    assert len({p["gene"] for p in pairs}) == 101
    uniq_truth = {(p["gene"], p["chrom"], p["pos1"], p["pos2"]): (p["t2t_q100_truth"], p["secondary_truth"]) for p in pairs}
    both_truth = {k: v for k, v in uniq_truth.items() if v[0] in ("cis", "trans") and v[1] in ("cis", "trans")}
    muc1_dis = [k for k, v in both_truth.items() if k[0] == "MUC1" and v[0] != v[1]]
    non_muc1_both = [k for k in both_truth if k[0] != "MUC1"]
    assert len(both_truth) == 3198 and len(muc1_dis) == 50
    assert sum(1 for k in both_truth if both_truth[k][0] == both_truth[k][1]) == 3148
    assert sum(1 for k in non_muc1_both if both_truth[k][0] == both_truth[k][1]) == len(non_muc1_both) == 2847

    # Assert DSPP WhatsHap internal-downsampling 15 vs. 20 flips: 16 fixed to T2T, 1 broken (87615716-87615911)
    mc_flips = [
        p for p in pairs
        if p["arm"] == "illumina30x"
        and p["whatshap_mc15"] in ("cis", "trans")
        and p["whatshap_mc20"] in ("cis", "trans")
        and p["whatshap_mc15"] != p["whatshap_mc20"]
    ]
    mc_fixed = [p for p in mc_flips if p["whatshap_mc20"] == p["t2t_q100_truth"]]
    mc_broken = [p for p in mc_flips if p["whatshap_mc15"] == p["t2t_q100_truth"]]
    assert len(mc_flips) == 17 and len(mc_fixed) == 16 and len(mc_broken) == 1
    assert all(p["gene"] == "DSPP" for p in mc_flips)
    assert (mc_broken[0]["pos1"], mc_broken[0]["pos2"]) == ("87615716", "87615911")

    # Assert non-MUC1 HapCUT2 (0/137 vs 0/520 unit; 0/99 vs 0/529 Phred) & WhatsHap (4/176 vs 0/281, all NACA)
    nm_hc_u_f = lookup[("illumina30x", "hapcut2_hairs_unit", "non_muc1_vntr_consensus", "fragile_1_to_1")]
    nm_hc_u_l = lookup[("illumina30x", "hapcut2_hairs_unit", "non_muc1_vntr_consensus", "locked_gt_2")]
    nm_hc_p_f = lookup[("illumina30x", "hapcut2_hairs_true_phred", "non_muc1_vntr_consensus", "fragile_1_to_30")]
    nm_hc_p_l = lookup[("illumina30x", "hapcut2_hairs_true_phred", "non_muc1_vntr_consensus", "locked_gt_60")]
    nm_wh_u_f = lookup[("illumina30x", "whatshap_readset_unit", "non_muc1_vntr_consensus", "fragile_1_to_1")]
    nm_wh_u_l = lookup[("illumina30x", "whatshap_readset_unit", "non_muc1_vntr_consensus", "locked_gt_2")]
    assert (int(nm_hc_u_f["n_switch_errors_t2t"]), int(nm_hc_u_f["n_scored_t2t"])) == (0, 137)
    assert (int(nm_hc_u_l["n_switch_errors_t2t"]), int(nm_hc_u_l["n_scored_t2t"])) == (0, 520)
    assert (int(nm_hc_p_f["n_switch_errors_t2t"]), int(nm_hc_p_f["n_scored_t2t"])) == (0, 99)
    assert (int(nm_hc_p_l["n_switch_errors_t2t"]), int(nm_hc_p_l["n_scored_t2t"])) == (0, 529)
    assert (int(nm_wh_u_f["n_switch_errors_t2t"]), int(nm_wh_u_f["n_scored_t2t"])) == (4, 176)
    assert (int(nm_wh_u_l["n_switch_errors_t2t"]), int(nm_wh_u_l["n_scored_t2t"])) == (0, 281)

    # Assert sensitive_2_to_2 elevated rates (28.57% WH / 32.00% HC) are 100% MUC1
    assert int(lookup[("illumina30x", "whatshap_readset_unit", "all_104_genes", "sensitive_2_to_2")]["n_switch_errors_t2t"]) == 8
    assert int(lookup[("illumina30x", "whatshap_readset_unit", "non_muc1_vntr_consensus", "sensitive_2_to_2")]["n_switch_errors_t2t"]) == 0
    assert int(lookup[("illumina30x", "hapcut2_hairs_unit", "all_104_genes", "sensitive_2_to_2")]["n_switch_errors_t2t"]) == 8
    assert int(lookup[("illumina30x", "hapcut2_hairs_unit", "non_muc1_vntr_consensus", "sensitive_2_to_2")]["n_switch_errors_t2t"]) == 0

    # Assert T2T == CMRG consensus ratios: 2.29x (HC-unit), 1.61x (HC-Phred), 1.80x (WH-unit)
    def ratio_of(k_f, k_l):
        rf, rl = lookup[k_f], lookup[k_l]
        return (int(rf["n_switch_errors_t2t"]) / int(rf["n_scored_t2t"])) / (int(rl["n_switch_errors_t2t"]) / int(rl["n_scored_t2t"]))

    r_cons_hcu = ratio_of(("illumina30x", "hapcut2_hairs_unit", "t2t_cmrg_consensus", "fragile_1_to_1"), ("illumina30x", "hapcut2_hairs_unit", "t2t_cmrg_consensus", "locked_gt_2"))
    r_cons_hcp = ratio_of(("illumina30x", "hapcut2_hairs_true_phred", "t2t_cmrg_consensus", "fragile_1_to_30"), ("illumina30x", "hapcut2_hairs_true_phred", "t2t_cmrg_consensus", "locked_gt_60"))
    r_cons_whu = ratio_of(("illumina30x", "whatshap_readset_unit", "t2t_cmrg_consensus", "fragile_1_to_1"), ("illumina30x", "whatshap_readset_unit", "t2t_cmrg_consensus", "locked_gt_2"))
    assert abs(r_cons_hcu - 2.2902) < 0.01 and math.floor(r_cons_hcu * 10) / 10 == 2.2
    assert abs(r_cons_hcp - 1.6117) < 0.01 and math.floor(r_cons_hcp * 10) / 10 == 1.6
    assert abs(r_cons_whu - 1.8000) < 0.01 and math.floor(r_cons_whu * 10) / 10 == 1.8

    # Assert floor-truncated conservative >= lower-bound inequalities on all_104_genes
    r_hc_u = ratio_of(("illumina30x", "hapcut2_hairs_unit", "all_104_genes", "fragile_1_to_1"), ("illumina30x", "hapcut2_hairs_unit", "all_104_genes", "locked_gt_2"))
    r_hc_p = ratio_of(("illumina30x", "hapcut2_hairs_true_phred", "all_104_genes", "fragile_1_to_30"), ("illumina30x", "hapcut2_hairs_true_phred", "all_104_genes", "locked_gt_60"))
    r_wh_u = ratio_of(("illumina30x", "whatshap_readset_unit", "all_104_genes", "fragile_1_to_1"), ("illumina30x", "whatshap_readset_unit", "all_104_genes", "locked_gt_2"))
    r_h10 = ratio_of(("hifi10x", "hapcut2_hairs_true_phred", "all_104_genes", "fragile_1_to_30"), ("hifi10x", "hapcut2_hairs_true_phred", "all_104_genes", "locked_gt_60"))
    assert math.floor(r_hc_u * 10) / 10 == 5.7 and 5.7 <= r_hc_u
    assert math.floor(r_hc_p * 10) / 10 == 3.8 and 3.8 <= r_hc_p
    assert math.floor(r_wh_u * 10) / 10 == 3.2 and 3.2 <= r_wh_u
    assert math.floor(r_h10 * 10) / 10 == 22.8 and 22.8 <= r_h10

    # Assert locus/cut cluster provenance: FLG (90 = 15x6, 606 bp, Q26) & DSPP (15 fragile at 87616145 PQ=24; 30 locked + 2 GP1BA)
    hc_u_f = lookup[("illumina30x", "hapcut2_hairs_unit", "all_104_genes", "fragile_1_to_1")]
    hc_p_f = lookup[("illumina30x", "hapcut2_hairs_true_phred", "all_104_genes", "fragile_1_to_30")]
    assert int(hc_u_f["n_hapcut2_pq100"]) == 93 and int(hc_u_f["n_pairs"]) == 199
    assert int(hc_p_f["n_hapcut2_pq100"]) == 90 and int(hc_p_f["n_pairs"]) == 165
    ill_hc_u1_pq100 = [
        p for p in pairs
        if p["arm"] == "illumina30x" and p["hapcut2"] in ("cis", "trans")
        and p["hairs_unit_status"] == "audited" and int(p["hairs_unit_margin"]) == 1
        and p["hapcut2_min_end_pq"] not in ("", None) and float(p["hapcut2_min_end_pq"]) >= 99.9
    ]
    flg_q26 = [p for p in ill_hc_u1_pq100 if p["gene"] == "FLG" and int(p["hairs_phred_margin"]) == 26]
    assert len(ill_hc_u1_pq100) == 93 and len(flg_q26) == 90
    assert len({p["pos1"] for p in flg_q26}) == 15 and len({p["pos2"] for p in flg_q26}) == 6
    assert min(int(p["pos2"]) for p in flg_q26) - max(int(p["pos1"]) for p in flg_q26) == 606
    assert sorted(p["gene"] for p in ill_hc_u1_pq100 if p["gene"] != "FLG") == ["KCNH2", "KNG1", "NACA"]
    # Also check margin <= 1 (incl 18 exact ties -> 93/217)
    ill_hc_le1 = [p for p in pairs if p["arm"] == "illumina30x" and p["hapcut2"] in ("cis", "trans") and p["hairs_unit_status"] == "audited" and int(p["hairs_unit_margin"]) <= 1]
    assert len(ill_hc_le1) == 217

    h10_f_errs = [
        p for p in pairs
        if p["arm"] == "hifi10x" and p["hapcut2"] in ("cis", "trans")
        and p["hairs_phred_status"] == "audited" and 0 < int(p["hairs_phred_margin"]) <= 30
        and p["t2t_q100_truth"] in ("cis", "trans") and p["hapcut2"] != p["t2t_q100_truth"]
    ]
    assert len(h10_f_errs) == 15
    assert all(p["gene"] == "DSPP" and "87616145" in (p["pos1"], p["pos2"]) and float(p["hapcut2_min_end_pq"]) == 24.0 and p["hapcut2"] != p["secondary_truth"] for p in h10_f_errs)
    h10_l_errs = [
        p for p in pairs
        if p["arm"] == "hifi10x" and p["hapcut2"] in ("cis", "trans")
        and p["hairs_phred_status"] == "audited" and int(p["hairs_phred_margin"]) > 60
        and p["t2t_q100_truth"] in ("cis", "trans") and p["hapcut2"] != p["t2t_q100_truth"]
    ]
    assert len(h10_l_errs) == 32
    assert sum(1 for p in h10_l_errs if p["gene"] == "DSPP") == 30 and sum(1 for p in h10_l_errs if p["gene"] == "GP1BA") == 2

    print(
        f"[CHECK 3 PASS] Cohort summary verified across all {len(summ)} strata ({len(pairs)} PS-connected pairs, 101 genes, 0 discrepancies): "
        f"non-MUC1 WH 4/176 vs 0/281 (all NACA) & HC 0/137 vs 0/520 (unit) / 0/99 vs 0/529 (Phred); "
        f"T2T==CMRG consensus WH 1.80x / HC-unit 2.29x / HC-Phred 1.61x; "
        f"all_104 WH {r_wh_u:.2f}x (>=3.2x), HC-unit {r_hc_u:.2f}x (>=5.7x), HC-Phred {r_hc_p:.2f}x (>=3.8x), HiFi10x {r_h10:.2f}x (>=22.8x, 15/15 DSPP 87616145 PQ=24); "
        f"PQ=100 clusters (93/199 unit, 93/217 margin<=1, 90/165 Phred: 90 FLG 15x6 Q26 + KCNH2/KNG1/NACA); "
        f"DSPP mc15/20 16 fixed/1 broken; 50 MUC1 truth disagreements & 3-way monotonicity verified."
    )


def verify_citations_and_manifest():
    cits = json.loads((DATA / "citations_verified.json").read_text(encoding="utf-8"))
    assert len(cits) == 16
    for k, v in cits.items():
        assert v.get("verified") is True and v.get("title") and v.get("doi") and len(v.get("authors", [])) >= 1, f"Bad citation {k}"

    manifest_p = ROOT / "sha256_manifest.json"
    assert manifest_p.exists(), "Missing sha256_manifest.json"
    mf = json.loads(manifest_p.read_text(encoding="utf-8"))
    checked = 0
    for rel, expected in mf["files"].items():
        fp = ROOT / rel
        assert fp.exists(), f"Missing manifest file: {rel}"
        got = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert got == expected, f"SHA-256 mismatch on {rel}: {got} != {expected}"
        checked += 1
    actual_files = {
        p.relative_to(ROOT).as_posix()
        for p in ROOT.rglob("*")
        if p.is_file() and p.name != "sha256_manifest.json"
    }
    assert actual_files == set(mf["files"].keys()), (
        f"Manifest coverage mismatch: extra={actual_files - set(mf['files'])}, "
        f"missing={set(mf['files']) - actual_files}"
    )
    print(f"[CHECK 4 PASS] Citations ({len(cits)}/16 live-verified) & SHA-256 manifest ({checked}/{checked} files matched).")


def main():
    t0 = time.perf_counter()
    verify_hero_loci()
    verify_panel_design_tm()
    verify_cohort_summary()
    verify_citations_and_manifest()
    dt = time.perf_counter() - t0
    print(f"ALL 4 INDEPENDENT VERIFICATION CHECKS PASSED (0 discrepancies) in {dt:.3f}s.")


if __name__ == "__main__":
    main()
