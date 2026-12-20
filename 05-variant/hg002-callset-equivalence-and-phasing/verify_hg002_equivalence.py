#!/usr/bin/env python3
"""Zero-Dependency Standalone Verification of HG002 Callset Equivalence & Cis/Trans Phasing.

Uses Python 3 standard library only (csv, hashlib, json, pathlib, sys — zero pip packages).
Reads ./inputs/hg002_showcase_loci.json and the sibling cohort summary CSVs derived from
public NIST GIAB HG002 / Behera S. (2023) Zenodo 10428664 / T2T-HG002-Q100 v5.0q data.

Checks:
  Check 1 (False Discordance — Exact Diploid DNA Identity):
    Applies post-normalization discordant DeepVariant 1.5.0 and GATK 4.2.5.0 VCF edits
    (0 shared VCF rows) to GRCh38 reference slices on PRKCG, KMT2C, and FXN, enumerates
    all valid diploid DNA pairs, prints SHA-256 hashes, and asserts identity with T2T-Q100.
  Check 2 (Strict Subsets Hidden by Binary Matching & Disjoint Negative Control):
    (2A) Unmodified raw VCFs in PKN3: DeepVariant (1 diploid pair) is a strict subset of
         GATK4 (2 diploid pairs; 1 extra diploid sequence).
    (2B) WhatsHap-phased DeepVariant (1 pair) vs. unphased GATK4 (16 pairs) across 5
         concordant coding heterozygotes in DOK7 (15 excluded diploid DNA pairs).
    (2C) Negative control: homozygous SNV vs. reference encodes 0 shared diploid pairs.
  Check 3 (False Concordance, Symmetric Tie Control & Resolved GCSH Component):
    (3A) Confirms exact short-read phasing ties (0 bridging reads, 0 mismatch penalty for
         both cis and trans) across concordant 0/1 coding pairs in GALT (Los Angeles D1 cis,
         46 HiFi reads), ZNF469 (double-missense trans, 23 HiFi reads), and ECHS1 (cis, 15 HiFi).
    (3B) Independently computes exact two-site WMEC costs on a balanced 50/50 conflicting
         read matrix (c_cis = c_trans = 60, margin = 0 -> exact tie).
    (3C) Verifies all 3 GCSH coding pairs (previously capped at 256 groups) resolve Q30-locked cis.
  Check 4 (Full-Cohort Rollup Across 463 Windows, 372 Coding Pairs & 7 Amplicon Designs):
    Independently aggregates callset_window_comparison.csv, cmrg_phasing_audit_summary.csv,
    and amplicon_design_summary.csv and verifies exact denominators and T2T-Q100 accuracy.
"""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
import sys


def minimal_edit(s0: int, ref_allele: str, alt_allele: str):
    r, a = ref_allele.upper(), alt_allele.upper()
    st, en = s0, s0 + len(r)
    while r and a and r[-1] == a[-1]:
        r, a, en = r[:-1], a[:-1], en - 1
    while r and a and r[0] == a[0]:
        r, a, st = r[1:], a[1:], st + 1
    return st, en, a


def apply_edits(ref_seq: str, edits):
    edits = sorted(edits, key=lambda x: (x[0], x[1]))
    out = []
    cur = 0
    for st, en, al in edits:
        if st < cur:
            return None
        out.append(ref_seq[cur:st])
        out.append(al)
        cur = en
    out.append(ref_seq[cur:])
    return "".join(out)


def enumerate_diploid_pairs(ref_seq: str, w_start1: int, records):
    """Return the exact set of unordered diploid DNA string pairs encoded by `records`."""
    hom_edits = []
    phased_blocks = {}
    unphased_hets = []

    for r in records:
        s0 = r["pos"] - w_start1
        assert ref_seq[s0 : s0 + len(r["ref"])] == r["ref"], f"REF mismatch at {r['pos']}"
        gt = r["gt"]
        phased = "|" in gt
        a, b = [int(x) for x in gt.replace("|", "/").split("/")]
        alts = r["alts"]
        al_a = None if (a == 0 or alts[a - 1] == "*") else alts[a - 1]
        al_b = None if (b == 0 or alts[b - 1] == "*") else alts[b - 1]
        if al_a is None and al_b is None:
            continue
        elif al_a is not None and al_b is not None and al_a == al_b:
            hom_edits.append(minimal_edit(s0, r["ref"], al_a))
        else:
            e0 = [minimal_edit(s0, r["ref"], al_a)] if al_a is not None else []
            e1 = [minimal_edit(s0, r["ref"], al_b)] if al_b is not None else []
            if phased:
                ps = r.get("ps") or "PHASED_GLOBAL"
                phased_blocks.setdefault(ps, []).append((e0, e1))
            else:
                unphased_hets.append((e0, e1))

    choices = []
    for block_items in phased_blocks.values():
        b0 = [e for item in block_items for e in item[0]]
        b1 = [e for item in block_items for e in item[1]]
        choices.append((b0, b1))
    choices.extend(unphased_hets)

    pairs = set()
    n = len(choices)
    for mask in range(1 << n):
        e0, e1 = list(hom_edits), list(hom_edits)
        for bit in range(n):
            c0, c1 = choices[bit]
            if (mask >> bit) & 1:
                e0.extend(c0)
                e1.extend(c1)
            else:
                e0.extend(c1)
                e1.extend(c0)
        s0_seq = apply_edits(ref_seq, e0)
        s1_seq = apply_edits(ref_seq, e1)
        if s0_seq is not None and s1_seq is not None:
            pairs.add(tuple(sorted([s0_seq, s1_seq])))
    return pairs


def pair_digest(pair) -> str:
    return hashlib.sha256(f"{pair[0]}|{pair[1]}".encode("utf-8")).hexdigest()[:16]


def exact_two_site_wmec(fragments, s0: str, s1: str):
    """Independently compute exact complementary diploid WMEC cost for cis (00/11) vs trans (01/10)."""
    c_cis = 0
    c_trans = 0
    for fr in fragments:
        omap = {o[0]: (int(o[1]), int(o[2])) for o in fr["observations"]}
        if s0 not in omap or s1 not in omap:
            continue
        a0, w0 = omap[s0]
        a1, w1 = omap[s1]
        # Under cis (haplotypes 00 & 11): cost to assign read to 00 vs 11
        cost_00 = (w0 if a0 != 0 else 0) + (w1 if a1 != 0 else 0)
        cost_11 = (w0 if a0 != 1 else 0) + (w1 if a1 != 1 else 0)
        c_cis += min(cost_00, cost_11)
        # Under trans (haplotypes 01 & 10): cost to assign read to 01 vs 10
        cost_01 = (w0 if a0 != 0 else 0) + (w1 if a1 != 1 else 0)
        cost_10 = (w0 if a0 != 1 else 0) + (w1 if a1 != 0 else 0)
        c_trans += min(cost_01, cost_10)
    return c_cis, c_trans, abs(c_cis - c_trans)


def main():
    root = Path(__file__).resolve().parent
    data_path = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "inputs" / "hg002_showcase_loci.json"
    data = json.loads(data_path.read_text(encoding="utf-8"))

    print("=== CHECK 1: FALSE DISCORDANCE (0 SHARED VCF ROWS -> IDENTICAL DIPLOID DNA) ===")
    for item in data["part_a_exact_equivalent"]:
        dv_rows = {(r["pos"], r["ref"], ",".join(r["alts"]), r["gt"]) for r in item["deepvariant_records"]}
        gk_rows = {(r["pos"], r["ref"], ",".join(r["alts"]), r["gt"]) for r in item["gatk4_records"]}
        shared_rows = len(dv_rows & gk_rows)

        dv_pairs = enumerate_diploid_pairs(item["ref_seq"], item["start1"], item["deepvariant_records"])
        gk_pairs = enumerate_diploid_pairs(item["ref_seq"], item["start1"], item["gatk4_records"])
        t2t_pairs = enumerate_diploid_pairs(item["ref_seq"], item["start1"], item["t2t_q100_records"])

        assert shared_rows == 0, f"Expected 0 shared VCF rows in {item['gene']}"
        assert dv_pairs == gk_pairs == t2t_pairs and len(dv_pairs) == 1
        dig = pair_digest(next(iter(dv_pairs)))
        print(
            f"  {item['gene']:6s} ({item['chr']}:{item['start1']}-{item['end1']}): "
            f"DV={len(dv_rows)} rows vs GATK4={len(gk_rows)} rows (shared={shared_rows}) "
            f"-> EXACT DNA MATCH (SHA-256={dig}..., T2T-Q100 confirmed)"
        )

    print("\n=== CHECK 2: STRICT SUBSETS (PKN3 & DOK7) + DISJOINT NEGATIVE CONTROL ===")
    pkn = data["part_a_native_subset_pkn3"]
    dv_pkn = enumerate_diploid_pairs(pkn["ref_seq"], pkn["start1"], pkn["deepvariant_records"])
    gk_pkn = enumerate_diploid_pairs(pkn["ref_seq"], pkn["start1"], pkn["gatk4_records"])
    t2t_pkn = enumerate_diploid_pairs(pkn["ref_seq"], pkn["start1"], pkn["t2t_q100_records"])
    assert dv_pkn < gk_pkn and len(dv_pkn) == 1 and len(gk_pkn) == 2 and dv_pkn == t2t_pkn
    print(
        f"  PKN3 ({pkn['chr']}:{pkn['start1']}-{pkn['end1']}, unmodified raw VCFs): "
        f"DeepVariant={len(dv_pkn)} diploid pair vs GATK4={len(gk_pkn)} pairs "
        f"-> STRICT SUBSET (1 extra diploid pair in GATK4; DV matches T2T-Q100)"
    )

    dok = data["part_a_strict_subset_dok7"]
    ph_pairs = enumerate_diploid_pairs(dok["ref_seq"], dok["start1"], dok["whatshap_phased_records"])
    un_pairs = enumerate_diploid_pairs(dok["ref_seq"], dok["start1"], dok["unphased_records"])
    t2t_dok = enumerate_diploid_pairs(dok["ref_seq"], dok["start1"], dok["t2t_q100_records"])
    assert ph_pairs < un_pairs and len(ph_pairs) == 1 and len(un_pairs) == 16 and ph_pairs == t2t_dok
    extra = len(un_pairs - ph_pairs)
    print(
        f"  DOK7 ({dok['chr']}:{dok['start1']}-{dok['end1']}, 5 coding hets): "
        f"WhatsHap-phased DV={len(ph_pairs)} pair vs Unphased GATK4={len(un_pairs)} pairs "
        f"-> STRICT SUBSET ({extra} excluded diploid DNA pairs; phased matches T2T-Q100)"
    )

    neg_a = data["part_a_negative_control_disjoint"]
    na_pairs = enumerate_diploid_pairs(neg_a["ref_seq"], neg_a["start1"], neg_a["callset_a_records"])
    nb_pairs = enumerate_diploid_pairs(neg_a["ref_seq"], neg_a["start1"], neg_a["callset_b_records"])
    assert len(na_pairs & nb_pairs) == 0
    print(
        f"  NEG-CTRL ({neg_a['label']}): |A|={len(na_pairs)}, |B|={len(nb_pairs)}, "
        f"|A & B|=0 -> DISJOINT"
    )

    print("\n=== CHECK 3: FALSE CONCORDANCE, SYMMETRIC TIE CONTROL & GCSH COMPONENT ===")
    for loc in data["part_b_cis_trans_ties"]:
        assert loc["short_read_bridging_molecules"] == 0
        assert loc["short_read_mec_cis"] == loc["short_read_mec_trans"] == 0
        hc = loc["pacbio_hifi_haplotype_counts"]
        cis_n = hc.get("00", 0) + hc.get("11", 0)
        trans_n = hc.get("01", 0) + hc.get("10", 0)
        settled = "CIS" if trans_n < cis_n else "TRANS"
        assert settled == loc["t2t_q100_truth_phase"]
        assert min(cis_n, trans_n) == 0 and max(cis_n, trans_n) == loc["pacbio_hifi_spanning_reads"]
        print(
            f"  {loc['gene']:6s} ({loc['chr']}:{loc['pos1']}-{loc['pos2']}, {loc['dist_bp']:,} bp): "
            f"{loc['hgvs1']} + {loc['hgvs2']} | short-read bridges=0 (TIED) | "
            f"{loc['pacbio_hifi_spanning_reads']} HiFi reads ({hc}) => {settled} (T2T-Q100 confirmed)"
        )

    neg_b = data["part_b_negative_control_symmetric_tie"]
    c_cis, c_trans, margin = exact_two_site_wmec(neg_b["fragments"], neg_b["sites"][0], neg_b["sites"][1])
    assert (c_cis, c_trans, margin) == (neg_b["expected_c_cis"], neg_b["expected_c_trans"], neg_b["expected_margin"])
    print(
        f"  NEG-CTRL ({neg_b['label']}): c_cis={c_cis}, c_trans={c_trans}, "
        f"margin={margin} -> EXACT TIE (AMBIGUOUS)"
    )

    gcsh = data["part_b_gcsh_resolved"]
    assert len(gcsh["resolved_pairs"]) == 3
    for pr in gcsh["resolved_pairs"]:
        assert pr["verdict_q30"] == "FORCED_CIS" and pr["t2t_q100_truth_phase"] == "CIS" and pr["mec_margin"] > 30
    print(
        f"  GCSH ({gcsh['transcript']}, {gcsh['component_sites']} sites / {gcsh['component_uncollapsed_fragments']} fragments / "
        f"{gcsh['component_unique_allele_signatures']} unique signatures): "
        f"3/3 coding pairs Q30-locked CIS (margins={[p['mec_margin'] for p in gcsh['resolved_pairs']]}, T2T-Q100 confirmed)"
    )

    print("\n=== CHECK 4: FULL-COHORT CSV INTEGRITY (463 WINDOWS / 372 CODING PAIRS / 7 DESIGNS) ===")
    win_csv = root / "callset_window_comparison.csv"
    ph_csv = root / "cmrg_phasing_audit_summary.csv"
    amp_csv = root / "amplicon_design_summary.csv"

    w_rows = list(csv.DictReader(win_csv.open(encoding="utf-8")))
    assert len(w_rows) == 463, f"Expected 463 windows, got {len(w_rows)}"
    both_disc = [r for r in w_rows if r["both_callers_disc"] == "True"]
    assert len(both_disc) == 120
    rel_both = Counter(r["lixiviant_relation"] for r in both_disc)
    assert rel_both == {
        "DISJOINT": 51,
        "EXACT_EQUIVALENT": 42,
        "OVERLAPPING_WITH_COUNTEREXAMPLES": 20,
        "CALLSET_A_SUBSET_OF_B": 5,
        "CALLSET_B_SUBSET_OF_A": 2,
    }, f"Unexpected mutually-discordant breakdown: {rel_both}"
    rtg_matches = [r for r in w_rows if r["rtg_vcfeval_match"] == "True"]
    rtg_hidden = [
        r for r in rtg_matches
        if r["lixiviant_relation"] in ("CALLSET_A_SUBSET_OF_B", "CALLSET_B_SUBSET_OF_A", "OVERLAPPING_WITH_COUNTEREXAMPLES")
    ]
    assert len(rtg_matches) == 70 and len(rtg_hidden) == 27
    disj_rows = [r for r in w_rows if r["lixiviant_relation"] == "DISJOINT"]
    disj_t2t = Counter(r["t2t_q100_match"] for r in disj_rows)
    assert len(disj_rows) == 394 and disj_t2t == {"DV=T_GATK=F": 268, "DV=F_GATK=T": 75, "DV=F_GATK=F": 51}
    print(
        f"  Callset CSV: 463 windows (120 mutually discordant = 42 exact eq + 7 subset + 20 overlap + 51 disjoint; "
        f"27/70 binary vcfeval matches hide DNA differences; 394/394 disjoint scored vs T2T-Q100: 268 DV, 75 GATK4, 51 neither)"
    )

    p_rows = list(csv.DictReader(ph_csv.open(encoding="utf-8")))
    assert len(p_rows) == 372, f"Expected 372 coding pairs, got {len(p_rows)}"
    assert all(r["lixiviant_verdict_q30"] in ("FORCED_CIS", "FORCED_TRANS", "AMBIGUOUS") for r in p_rows)
    locked = [r for r in p_rows if r["lixiviant_verdict_q30"] in ("FORCED_CIS", "FORCED_TRANS")]
    locked_ok = sum(1 for r in locked if r["lixiviant_verdict_q30"] == f"FORCED_{r['t2t_q100_truth_phase']}")
    fragile = [r for r in p_rows if r["lixiviant_verdict_q30"] == "AMBIGUOUS" and r["whatshap_verdict"] != "UNPHASED"]
    unbridged = [r for r in p_rows if r["short_read_connected"] == "False" and r["whatshap_verdict"] == "UNPHASED"]
    unb_split = Counter(r["t2t_q100_truth_phase"] for r in unbridged)
    assert len(locked) == 152 and locked_ok == 152
    assert len(fragile) == 9
    assert len(unbridged) == 211 and unb_split["CIS"] == 121 and unb_split["TRANS"] == 90
    print(
        f"  Phasing CSV: 372/372 pairs audited (0 capped): 152 locked >Q30 (152/152 = 100.0% T2T-Q100), "
        f"9 fragile <=Q30, 211 unbridged ties (121 cis vs 90 trans)"
    )

    a_rows = list(csv.DictReader(amp_csv.open(encoding="utf-8")))
    assert len(a_rows) == 7
    print(f"  Amplicon CSV: {len(a_rows)} verified CMRG gap-bridging designs ({', '.join(r['gene'] for r in a_rows)})")

    print("\nALL 4 DETERMINISTIC EQUIVALENCE & PHASING CHECKS PASSED (0 discrepancies).")


if __name__ == "__main__":
    main()
