#!/usr/bin/env python3
"""Zero-dependency standalone verifier for unaligned-quartet-splits (Python 3 stdlib only, < 1 s).

Independently recomputes from frozen public/sanitized companion files (zero Lixiviant dependency):
  1. SHA-256 integrity across all staged inputs, embedded FASTA records, and sanitized summary tables.
  2. Byte-for-byte gap-erasure identity across ClustalW 2.1, MUSCLE v5.3, and MAFFT v7.526 (--auto)
     on YKR045C (Anc_1.237) and YER046W (Anc_7.212).
  3. Poly-Q CAG trinucleotide expansion in S. uvarum YKR045C (159 vs 24/17 CAGs; 450 bp span).
  4. Exact complete-case Jukes-Cantor 4-point distances, 2+2 informative site counts, and gap counts
     confirming aligner-induced topology reversals across ClustalW 2.1, MUSCLE v5.3, and MAFFT v7.526.
  5. Exact 150-locus (600-quartet) and 24-quartet flip denominators (including 23/24 ClustalW-vs-MUSCLE
     JC & HKY+G flips and modern MUSCLE v5.3 vs MAFFT v7.526 IQ-TREE 3.1.4 flips).
  6. Positive control (16-locus Ensembl mammalian CDS, 6,333 bp, 607:1:1 informative sites) and
     negative/null control (1,200-bp exact symmetric quartet, 120:120:120 informative sites, spread=0).
  7. Consistency checks across all staged IQ-TREE 3.1.4 and Lixiviant summary tables.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import time
from pathlib import Path

COMP_DIR = Path(__file__).resolve().parent
DATA_DIR = COMP_DIR / "verifier_inputs"
RESULTS_DIR = COMP_DIR / "results"
ACGT = {"A", "C", "G", "T"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_fasta_text(text: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf).upper()
            cur = line[1:].split()[0]
            buf = []
        elif cur is not None:
            buf.append(line)
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs


def load_sequence_bundle() -> dict[str, dict[str, str]]:
    bundle_path = DATA_DIR / "quartet_sequences_and_alignments.json"
    obj = json.loads(bundle_path.read_text(encoding="utf-8"))
    parsed: dict[str, dict[str, str]] = {}
    for fname, entry in obj["files"].items():
        raw_bytes = entry["fasta_utf8"].encode("utf-8")
        got = hashlib.sha256(raw_bytes).hexdigest()
        assert got == entry["sha256"], f"Embedded FASTA SHA-256 mismatch for {fname}: {got} != {entry['sha256']}"
        assert len(raw_bytes) == entry["bytes"], f"Embedded FASTA byte-length mismatch for {fname}"
        parsed[fname] = parse_fasta_text(entry["fasta_utf8"])
    return parsed


def complete_columns(aln: dict[str, str], taxa: tuple[str, str, str, str]) -> tuple[int, list[tuple[str, str, str, str]]]:
    rows = [aln[t] for t in taxa]
    L = len(rows[0])
    assert all(len(r) == L for r in rows), "Alignment rows must share equal length"
    cols = [
        (rows[0][i], rows[1][i], rows[2][i], rows[3][i])
        for i in range(L)
        if rows[0][i] in ACGT and rows[1][i] in ACGT and rows[2][i] in ACGT and rows[3][i] in ACGT
    ]
    return L, cols


def jc_four_point(cols: list[tuple[str, str, str, str]]) -> tuple[int, list[float], dict[str, int]]:
    n = len(cols)

    def d(i: int, j: int) -> float:
        p = sum(1 for row in cols if row[i] != row[j]) / n
        return -0.75 * math.log(1.0 - (4.0 / 3.0) * p)

    sums = [d(0, 1) + d(2, 3), d(0, 2) + d(1, 3), d(0, 3) + d(1, 2)]
    best = min(range(3), key=lambda k: sums[k])
    p0 = sum(1 for a, b, c, d_ in cols if a == b and c == d_ and a != c)
    p1 = sum(1 for a, b, c, d_ in cols if a == c and b == d_ and a != b)
    p2 = sum(1 for a, b, c, d_ in cols if a == d_ and b == c and a != b)
    return best, sums, {"S0": p0, "S1": p1, "S2": p2}


def verify_sha256_manifest() -> tuple[int, int]:
    manifest_path = DATA_DIR / "sha256_manifest.json"
    assert manifest_path.exists(), f"Missing manifest file: {manifest_path}"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    checked_files = 0
    for rel, info in manifest.get("staged_files", {}).items():
        p = COMP_DIR / rel
        assert p.exists(), f"Missing manifest file: {rel}"
        got = sha256_file(p)
        assert got == info["sha256"], f"SHA-256 mismatch for {rel}: {got} != {info['sha256']}"
        checked_files += 1
    assert checked_files >= 11, f"Expected >=11 staged file manifest entries, got {checked_files}"

    bundle = json.loads((DATA_DIR / "quartet_sequences_and_alignments.json").read_text(encoding="utf-8"))
    checked_fastas = 0
    for fname, info in manifest.get("embedded_fasta_records", {}).items():
        assert fname in bundle["files"], f"Missing embedded FASTA record: {fname}"
        entry = bundle["files"][fname]
        got = hashlib.sha256(entry["fasta_utf8"].encode("utf-8")).hexdigest()
        assert got == info["sha256"], f"Embedded FASTA manifest mismatch for {fname}"
        checked_fastas += 1
    assert checked_fastas == 9, f"Expected 9 embedded FASTA records, got {checked_fastas}"

    print(
        f"[PASS] SHA-256 manifest verified: {checked_files}/{checked_files} staged files + "
        f"{checked_fastas}/{checked_fastas} embedded FASTA records exact match"
    )
    return checked_files, checked_fastas


def audit_locus(
    bundle: dict[str, dict[str, str]],
    name: str,
    prefix: str,
    taxa: tuple[str, str, str, str],
    expected_splits: dict[str, int],
) -> None:
    raw = bundle[f"{prefix}_unaligned.fa"]
    alns = {
        "ClustalW 2.1": bundle[f"{prefix}_clustalw.fa"],
        "MUSCLE v5.3": bundle[f"{prefix}_muscle5.fa"],
        "MAFFT v7.526": bundle[f"{prefix}_mafft_auto.fa"],
    }
    for t in taxa:
        assert set(raw[t]).issubset(ACGT), f"Non-ACGT symbol in {name}:{t}"
        for label, aln in alns.items():
            assert aln[t].replace("-", "") == raw[t], f"Gap-erasure mismatch on {name} {label}:{t}"

    a, b, c, d = taxa
    split_names = [
        f"{{{a},{b}}}|{{{c},{d}}} [TRUE]",
        f"{{{a},{c}}}|{{{b},{d}}} [FALSE]",
        f"{{{a},{d}}}|{{{b},{c}}} [FALSE]",
    ]
    print(f"=== {name} ({', '.join(taxa)}) ===")
    print("  Raw ungapped lengths:", {t: len(raw[t]) for t in taxa})
    if name == "YKR045C":
        cag = {t: raw[t].count("CAG") for t in ("Suva", "Skud", "Smik")}
        assert cag == {"Suva": 159, "Skud": 24, "Smik": 17}
        span = max(len(raw[t]) for t in taxa) - min(len(raw[t]) for t in taxa)
        assert span == 450, f"Expected 450 bp span on YKR045C, got {span}"
        print(f"  Poly-Q CAG counts: {cag} ({span} bp span)")
    print("  Gap-erasure check: PASS (ClustalW 2.1, MUSCLE v5.3, MAFFT v7.526 strip identically to raw DNA)")
    for label, aln in alns.items():
        L, cols = complete_columns(aln, taxa)
        best, sums, pats = jc_four_point(cols)
        order = sorted(range(3), key=lambda k: sums[k])
        margin = sums[order[1]] - sums[order[0]]
        print(
            f"  {label:12s}: {L:4d} cols ({len(cols):3d} complete, {L - len(cols):4d} gapped) | "
            f"2+2={pats} | JC 4-pt=S{best} ({split_names[best]}), margin={margin:.4f}"
        )
        assert best == expected_splits[label], f"{name} {label}: got S{best}, expected S{expected_splits[label]}"


def audit_screens() -> None:
    rows150 = list(csv.DictReader((DATA_DIR / "ygob_150_loci_aligner_flip_screen.csv").open(encoding="utf-8")))
    assert len(rows150) == 600
    loci150 = {r["scer_id"] for r in rows150}
    assert len(loci150) == 150
    flips_q = [r for r in rows150 if r["cw_vs_m5_flip"] == "True"]
    flips_l = {r["scer_id"] for r in flips_q}
    assert len(flips_q) == 98 and len(flips_l) == 81

    rows24 = list(csv.DictReader((DATA_DIR / "top_flipped_quartets_iqtree_audit.csv").open(encoding="utf-8")))
    assert len(rows24) == 24, f"Expected 24 rows in top_flipped_quartets_iqtree_audit.csv, got {len(rows24)}"
    both24 = sum(1 for r in rows24 if r["both_jc_hky_flip"] == "True")
    assert both24 == 23

    mod24_path = RESULTS_DIR / "top24_flipped_quartets_iqtree3_muscle_vs_mafft.csv"
    mod24 = list(csv.DictReader(mod24_path.open(encoding="utf-8")))
    assert len(mod24) == 24
    m_jc = sum(1 for r in mod24 if r["m5_vs_mafft_flip_jc"] == "True")
    m_hky = sum(1 for r in mod24 if r["m5_vs_mafft_flip_hky"] == "True")
    m_mfp = sum(1 for r in mod24 if r["m5_vs_mafft_flip_mfp"] == "True")
    assert (m_jc, m_hky, m_mfp) == (10, 13, 12)

    print("=== Cohort Screens (Independent CSV Recomputation) ===")
    print(f"  YGOB 150-locus screen (ClustalW 2.1 vs MUSCLE v5.3): {len(flips_q)}/600 quartets ({100*len(flips_q)/600:.1f}%), {len(flips_l)}/150 loci ({100*len(flips_l)/150:.1f}%)")
    print(f"  Top 24 flipped quartets (IQ-TREE 2.4.0 CW vs M5): {both24}/24 ({100*both24/24:.1f}%) flip under both JC & HKY+G")
    print(f"  Top 24 flipped quartets (IQ-TREE 3.1.4 MUSCLE v5.3 vs MAFFT v7.526): MFP={m_mfp}/24 ({100*m_mfp/24:.1f}%), HKY+G={m_hky}/24 ({100*m_hky/24:.1f}%), JC={m_jc}/24 ({100*m_jc/24:.1f}%)")


def audit_controls(bundle: dict[str, dict[str, str]]) -> None:
    obj = json.loads((DATA_DIR / "positive_control_mammals_16loci.json").read_text(encoding="utf-8"))
    taxa = tuple(obj["taxa"])
    assert taxa == ("Human", "Chimp", "Mouse", "Rat")
    total_bp = 0
    s0 = s1 = s2 = 0
    min_ident = 1.0
    for loc in obj["loci"]:
        seqs = loc["seqs"]
        lens = [len(seqs[t]) for t in taxa]
        assert len(set(lens)) == 1
        L = lens[0]
        total_bp += L
        a, b, c, d = [seqs[t] for t in taxa]
        for x, y in [(a, b), (a, c), (a, d), (b, c), (b, d), (c, d)]:
            ident = sum(1 for i in range(L) if x[i] == y[i]) / L
            min_ident = min(min_ident, ident)
        s0 += sum(1 for i in range(L) if a[i] == b[i] and c[i] == d[i] and a[i] != c[i])
        s1 += sum(1 for i in range(L) if a[i] == c[i] and b[i] == d[i] and a[i] != b[i])
        s2 += sum(1 for i in range(L) if a[i] == d[i] and b[i] == c[i] and a[i] != b[i])
    assert len(obj["loci"]) == 16 and total_bp == 6333 and (s0, s1, s2) == (607, 1, 1)
    assert abs(min_ident * 100.0 - 81.8) < 0.1, f"Unexpected min_ident: {min_ident}"
    print("=== Positive Control: 16 Single-Copy Mammalian Coding Orthologs (Ensembl CC0) ===")
    print(f"  Loci: 16 | Total length: {total_bp} bp | Min pairwise identity: {min_ident*100:.1f}% | 2+2=({s0}, {s1}, {s2})")

    null_aln = bundle["negative_control_symmetric_quartet_1200bp.fa"]
    ntaxa = ("T1", "T2", "T3", "T4")
    L, cols = complete_columns(null_aln, ntaxa)
    assert L == 1200 and len(cols) == 1200
    _, sums, pats = jc_four_point(cols)
    assert pats == {"S0": 120, "S1": 120, "S2": 120}
    diffs = {
        f"{ntaxa[i]}-{ntaxa[j]}": sum(1 for row in cols if row[i] != row[j])
        for i in range(4) for j in range(i + 1, 4)
    }
    assert set(diffs.values()) == {288}, f"Asymmetric null diffs: {diffs}"
    margin = max(sums) - min(sums)
    assert margin < 1e-12
    print("=== Negative / Null Control: 1,200-bp Exact Symmetric 4-Taxon Quartet ===")
    print(f"  Length: {L} bp | All 6 pairwise Hamming diffs: 288/1200 (24.0%) | 2+2={pats} | JC 4-pt spread={margin:.6f}")


def audit_staged_tables() -> None:
    iq = list(csv.DictReader((RESULTS_DIR / "iqtree3_and_modern_aligners_baseline.csv").open(encoding="utf-8")))
    assert len(iq) == 59
    ykr = [r for r in iq if r["locus"] == "YKR045C"]
    cw_splits = {r["iqtree_split_index"] for r in ykr if r["aligner"].startswith("ClustalW")}
    m5_splits = {r["iqtree_split_index"] for r in ykr if r["aligner"].startswith("MUSCLE")}
    mf_splits = {r["iqtree_split_index"] for r in ykr if r["aligner"].startswith("MAFFT")}
    assert (cw_splits, m5_splits, mf_splits) == ({"0"}, {"1"}, {"2"})
    null_iq = {r["requested_model"]: r["iqtree_split_index"] for r in iq if r["locus"] == "Null_symmetric_1200bp"}
    assert null_iq == {"MFP": "2", "JC": "0", "GTR+G": "1"}

    au = list(csv.DictReader((RESULTS_DIR / "alignment_uniform_phylogeny.csv").open(encoding="utf-8")))
    assert len(au) == 54
    heroes = [r for r in au if any(k in r["dataset"].lower() for k in ("ykr045c", "yer046w", "ygl081w"))]
    assert len(heroes) == 33 and all(r["outcome"] == "unresolved" and r["verified"] == "True" for r in heroes)
    mam_res = [r for r in au if r["dataset"].startswith("Mammal") and r["outcome"] == "resolved"]
    assert len(mam_res) == 3 and all(r["resolved_splits"] == "{Chimp,Human}|{Mouse,Rat}" for r in mam_res)
    syn_res = [r for r in au if r["run_id"] == "synthetic_256bp_default_gtr_tkf92"]
    assert len(syn_res) == 1 and syn_res[0]["outcome"] == "resolved" and syn_res[0]["resolved_splits"] == "{A,B}|{C,D}"
    null_au = [r for r in au if r["run_id"].startswith("null1200_")]
    assert len(null_au) == 3 and all(r["outcome"] == "unresolved" and r["verified"] == "True" for r in null_au)

    pa = list(csv.DictReader((RESULTS_DIR / "phylo_sequence_audit.csv").open(encoding="utf-8")))
    assert len(pa) == 61 and all(r["verified"] == "True" for r in pa)
    gapped = [r for r in pa if any(k in r["run_id"] for k in ("ykr045c", "yer046w", "ygl081w"))]
    assert len(gapped) == 16 and all(r["outcome"] in ("unresolved", "gap_sensitive") for r in gapped)
    six_gtr = [r for r in pa if r["run_id"] == "zero_indel_all6sp_gtr"]
    assert len(six_gtr) == 15 and sum(1 for r in six_gtr if r["outcome"] == "resolved") == 11
    null_pa = [r for r in pa if r["run_id"].startswith("null1200_")]
    assert len(null_pa) == 3 and all(r["outcome"] == "unresolved" for r in null_pa)

    tn93_eig = list(csv.DictReader((RESULTS_DIR / "phylo_sequence_audit_tn93_eigenchannel.csv").open(encoding="utf-8")))
    assert len(tn93_eig) == 6 and all(r["verified"] == "True" for r in tn93_eig)
    assert [r["run_id"] for r in tn93_eig if r["outcome"] == "resolved"] == ["tn93_zero_q4_all"]

    qm = list(csv.DictReader((RESULTS_DIR / "quartet_masking_bounds.csv").open(encoding="utf-8")))
    assert len(qm) == 10
    by_id = {r["run_id"]: r for r in qm}
    assert by_id["thresh_k80_yeast_short_branch"]["rho_star"] == "771/102400"
    assert by_id["thresh_eq4_yeast_mixture"]["rho_star"] == "9/2048"
    assert by_id["thresh_k80_mammal_regime"]["rho_star"] == "20964/390625"
    assert by_id["hc_mammal16_pos_ctrl"]["outcome"] == "unique_survivor" and by_id["hc_mammal16_pos_ctrl"]["surviving_splits"] == "0"
    assert by_id["hc_null1200_neg_ctrl"]["outcome"] == "ambiguous" and by_id["hc_null1200_neg_ctrl"]["surviving_splits"] == "0,1,2"
    assert by_id["hc_ykr045c_cw_reject_gaps"]["outcome"] == "refused"
    print(
        "=== Staged Baseline & Lixiviant Tables: PASS "
        "(59 IQ-TREE 3, 54 AU, 61 audit, 6 TN93 eigenchannel, 10 masking rows verified) ==="
    )


def main() -> None:
    t0 = time.perf_counter()
    verify_sha256_manifest()
    bundle = load_sequence_bundle()
    print()
    # On YKR045C MAFFT v7.526, 2+2=(12,8,11) so JC 4-pt picks S0 narrowly while IQ-TREE 3.1.4 ML picks S2 (82% MFP / 79% GTR+G / 56% JC)
    audit_locus(bundle, "YKR045C", "hero_ykr045c", ("Smik", "Skud", "Suva", "Lklu"), {"ClustalW 2.1": 0, "MUSCLE v5.3": 1, "MAFFT v7.526": 0})
    print()
    audit_locus(bundle, "YER046W", "control_yer046w", ("Scer", "Suva", "Ncas", "Lklu"), {"ClustalW 2.1": 1, "MUSCLE v5.3": 0, "MAFFT v7.526": 0})
    print()
    audit_screens()
    print()
    audit_controls(bundle)
    print()
    audit_staged_tables()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.3f}s (exit 0).")


if __name__ == "__main__":
    main()
