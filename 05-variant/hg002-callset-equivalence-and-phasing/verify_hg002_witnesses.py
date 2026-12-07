#!/usr/bin/env python3
"""10-Second Zero-Dependency Verification of HG002 Callset Equivalence & Cis/Trans Ties.

Uses Python 3 standard library only (hashlib, json, pathlib, sys — zero pip packages).
Reads ./inputs/hg002_showcase_witnesses.json (frozen public GRCh38 windows & observations
from NIST GIAB HG002 / Behera S. 2023 Zenodo 10428664 / T2T-HG002-Q100 v5.0q).

Checks:
  Check 1 (False Discordance — Exact Diploid DNA Identity):
    Applies bcftools-norm-discordant DeepVariant 1.5.0 and GATK 4.2.5.0 VCF edits
    (0 shared VCF rows) on PRKCG, KMT2C, and FXN, reconstructs every valid diploid
    DNA haplotype pair, prints SHA-256 hashes, and asserts exact identity with T2T-Q100.
  Check 2 (Strict Subsets Hidden by Binary Haplotype Matching — PKN3 & DOK7):
    (2A) Unmodified raw VCFs in PKN3: DeepVariant 1.5.0 (1 diploid pair) is a strict
         subset of GATK 4.2.5.0 (2 diploid pairs; 1 extra diploid sequence).
    (2B) WhatsHap-phased DeepVariant (1 pair) vs. unphased GATK4 (16 pairs) across 5
         concordant coding hets in DOK7 (15 excluded diploid DNA pairs).
  Check 3 (False Concordance — Short-Read Cis/Trans Ties & HiFi Resolution):
    Verifies exact short-read phasing ties (0 bridging reads; 0 mismatch penalty for
    both cis and trans) across 100%-concordant 0/1 coding pairs in three autosomal
    recessive genes: GALT (1,024 bp; p.Leu218= + p.Asn314Asp, Los Angeles D1 cis),
    ZNF469 (2,232 bp; p.Leu2698Gln + p.Arg3442Thr double-missense trans), and ECHS1
    (2,680 bp; p.Thr75Ile + p.Val11Ala double-missense cis), confirmed by single-
    molecule PacBio HiFi Revio 48x spanning reads and T2T-HG002-Q100 v5.0q.
"""

import hashlib
import json
from pathlib import Path
import sys


def minimal_edit(s0, ref_allele, alt_allele):
    r, a = ref_allele.upper(), alt_allele.upper()
    st, en = s0, s0 + len(r)
    while r and a and r[-1] == a[-1]:
        r, a, en = r[:-1], a[:-1], en - 1
    while r and a and r[0] == a[0]:
        r, a, st = r[1:], a[1:], st + 1
    return st, en, a


def apply_edits(ref_seq, edits):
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


def enumerate_diploid_pairs(ref_seq, w_start1, records):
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


def pair_digest(pair):
    h = hashlib.sha256(f"{pair[0]}|{pair[1]}".encode("utf-8")).hexdigest()
    return h[:16]


def main():
    data_path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parent / "inputs" / "hg002_showcase_witnesses.json"
    )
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

    print("\n=== CHECK 2: STRICT SUBSETS HIDDEN BY BINARY MATCHING (PKN3 & DOK7) ===")
    pkn = data["part_a_native_subset_pkn3"]
    dv_pkn = enumerate_diploid_pairs(pkn["ref_seq"], pkn["start1"], pkn["deepvariant_records"])
    gk_pkn = enumerate_diploid_pairs(pkn["ref_seq"], pkn["start1"], pkn["gatk4_records"])
    t2t_pkn = enumerate_diploid_pairs(pkn["ref_seq"], pkn["start1"], pkn["t2t_q100_records"])
    assert dv_pkn < gk_pkn and len(dv_pkn) == 1 and len(gk_pkn) == 2 and dv_pkn == t2t_pkn
    print(
        f"  PKN3 ({pkn['chr']}:{pkn['start1']}-{pkn['end1']}, unmodified raw VCFs): "
        f"DeepVariant={len(dv_pkn)} diploid pair vs GATK4={len(gk_pkn)} pairs "
        f"-> STRICT SUBSET (1 extra diploid DNA pair in GATK4; DV matches T2T-Q100)"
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

    print("\n=== CHECK 3: FALSE CONCORDANCE (100% ROW-CONCORDANT 0/1 -> CIS/TRANS TIE) ===")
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
            f"{loc['pacbio_hifi_spanning_reads']} HiFi spanning reads ({hc}) => {settled} (T2T-Q100 confirmed)"
        )

    print("\nALL 3 DETERMINISTIC WITNESS CHECKS PASSED (0 discrepancies).")


if __name__ == "__main__":
    main()
