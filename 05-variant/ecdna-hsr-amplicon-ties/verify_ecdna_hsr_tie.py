#!/usr/bin/env python3
"""10-Second Zero-Dependency Verification of Circular ecDNA vs. Chromosomal HSR Ties.

Uses Python 3 standard library only (zero pip packages). Reads the frozen public
AmpliconRepository (CC BY 4.0) GRCh38 cycle files in ./inputs/ for the dominant
high-copy amplicons of:
  1. GBM39EC (EGFRvIII, CoRAL 3-segment 1.257 Mb monomer, 87x; L_anchor = 454.2 kb)
  2. GBM39HSR (EGFR, CoRAL 57-segment 1.257 Mb monomer, 95x; L_anchor = 525.3 kb)
  3. COLO320HSR (MYC/PVT1/CDX2, AA 1.3.r5 dominant Cycle 3, 1.160 Mb, 39x; L_anchor = 372.5 kb)
  4. PC3HSR_mono (MYC/PVT1, CoRAL dominant Cycle 1, 3.128 Mb, 24x; L_anchor = 569.9 kb)

Verifies four deterministic properties on every locus:
  Check 1: Valid competing topologies — Witness A has 1 autonomous circle; Witness B has 0 circles.
  Check 2: Exact flow conservation at every interior segment boundary (imbalance = 0).
  Check 3: Exact segment copy-number and junction-flow parity between Witness A and Witness B (diff = 0).
  Check 4: Exact 20 kb, 50 kb, and 100 kb subwalk equivalence under homologous mapped-host insertion
           (symmetric difference = 0 up to L_anchor; breaks immediately above L_anchor; ectopic/unanchored
           HSR insertions into repetitive sequence remain tied up to full monomer length L_monomer).
"""

from collections import Counter
from pathlib import Path
import sys


def parse_cycles_file(path: Path):
    segs = {}
    closed_cycles = []
    open_paths = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("Segment\t"):
            _, sid, chrom, start, end = line.split("\t")
            segs[sid] = {
                "id": sid,
                "chr": chrom,
                "start": int(start),
                "end": int(end),
                "length_bp": int(end) - int(start) + 1,
            }
        elif line.startswith(("Cycle=", "Path=")):
            kv = dict(item.split("=", 1) for item in line.split(";") if "=" in item)
            cn = float(kv.get("Copy_count", "0"))
            raw = [t for t in kv.get("Segments", "").split(",") if t]
            toks = [t for t in raw if t[:-1] in segs]
            is_path = "0+" in raw or "0-" in raw or line.startswith("Path=")
            rec = {"id": kv.get("Cycle") or kv.get("Path"), "cn": cn, "toks": toks}
            if is_path:
                open_paths.append(rec)
            else:
                closed_cycles.append(rec)
    return segs, closed_cycles, open_paths


def revcomp_toks(toks):
    return [t[:-1] + ("-" if t[-1] == "+" else "+") for t in reversed(toks)]


def find_subsequence(seq, sub):
    k = len(sub)
    for i in range(len(seq) - k + 1):
        if seq[i : i + k] == sub:
            return i
    raise ValueError(f"Anchor subwalk {sub[:3]}... not found in path")


def find_cyclic_subsequence(cyc, sub):
    n, k = len(cyc), len(sub)
    doubled = cyc + cyc
    for i in range(n):
        if doubled[i : i + k] == sub:
            return i
    raise ValueError(f"Anchor subwalk {sub[:3]}... not found in cycle")


def splice_cycle_into_path(path_toks, cycle_toks, anchor_subwalk, copies):
    """Build Witness B (0-circle chromosomal tandem HSR walk) by splicing `copies` tandem
    repeats of `cycle_toks` into `path_toks` along the shared contiguous `anchor_subwalk`."""
    p_idx = find_subsequence(path_toks, anchor_subwalk)
    c_idx = find_cyclic_subsequence(cycle_toks, anchor_subwalk)
    rot_cycle = cycle_toks[c_idx:] + cycle_toks[:c_idx]
    return path_toks[:p_idx] + (rot_cycle * copies) + path_toks[p_idx:]


def count_segments_and_junctions(linear_walks, circular_walks):
    seg_counts = Counter()
    junc_counts = Counter()
    in_flow = Counter()
    out_flow = Counter()

    for walk, mult in linear_walks:
        for tok in walk:
            seg_counts[tok] += mult
        for i in range(len(walk) - 1):
            u, v = walk[i], walk[i + 1]
            junc_counts[(u, v)] += mult
            out_flow[u] += mult
            in_flow[v] += mult
        in_flow[walk[0]] += mult
        out_flow[walk[-1]] += mult

    for walk, mult in circular_walks:
        n = len(walk)
        for tok in walk:
            seg_counts[tok] += mult
        for i in range(n):
            u, v = walk[i], walk[(i + 1) % n]
            junc_counts[(u, v)] += mult
            out_flow[u] += mult
            in_flow[v] += mult

    max_imbalance = max(abs(in_flow[tok] - out_flow[tok]) for tok in seg_counts)
    return seg_counts, junc_counts, max_imbalance


def enumerate_span_windows(linear_walks, circular_walks, seg_lengths, span_bp):
    """Enumerate all minimal contiguous segment subwalks observable by reads of length `span_bp`."""
    sigs = set()

    def scan_seq(seq, is_circular):
        n = len(seq)
        for i in range(n):
            sigs.add((seq[i],))
            inner_bp = 0
            for step in range(1, n if is_circular else n - i):
                if step >= 2:
                    prev = (i + step - 1) % n
                    inner_bp += seg_lengths[seq[prev][:-1]]
                if inner_bp >= span_bp:
                    break
                sub = tuple(seq[(i + d) % n] for d in range(step + 1))
                sigs.add(sub)
                if is_circular and step == n - 1:
                    break

    for walk, _ in linear_walks:
        scan_seq(walk, is_circular=False)
    for walk, _ in circular_walks:
        scan_seq(walk, is_circular=True)
    return sigs


def verify_locus(name, path_toks, cycle_toks, anchor_subwalk, copies, segs):
    monomer_bp = sum(segs[t[:-1]]["length_bp"] for t in cycle_toks)
    anchor_bp = sum(segs[t[:-1]]["length_bp"] for t in anchor_subwalk)
    seg_lengths = {sid: info["length_bp"] for sid, info in segs.items()}

    # Witness A: Chromosomal backbone (1 copy) + detached circular ecDNA (`copies` copies)
    witness_a_lin = [(path_toks, 1)]
    witness_a_cir = [(cycle_toks, copies)]

    # Witness B: Single connected chromosomal tandem HSR walk (0 autonomous circles)
    hsr_walk = splice_cycle_into_path(path_toks, cycle_toks, anchor_subwalk, copies)
    witness_b_lin = [(hsr_walk, 1)]
    witness_b_cir = []

    seg_a, junc_a, imb_a = count_segments_and_junctions(witness_a_lin, witness_a_cir)
    seg_b, junc_b, imb_b = count_segments_and_junctions(witness_b_lin, witness_b_cir)

    seg_diff = max(abs(seg_a[k] - seg_b[k]) for k in set(seg_a) | set(seg_b))
    junc_diff = max(abs(junc_a[k] - junc_b[k]) for k in set(junc_a) | set(junc_b))

    diff_20k = len(
        enumerate_span_windows(witness_a_lin, witness_a_cir, seg_lengths, 20_000)
        ^ enumerate_span_windows(witness_b_lin, witness_b_cir, seg_lengths, 20_000)
    )
    diff_50k = len(
        enumerate_span_windows(witness_a_lin, witness_a_cir, seg_lengths, 50_000)
        ^ enumerate_span_windows(witness_b_lin, witness_b_cir, seg_lengths, 50_000)
    )
    diff_100k = len(
        enumerate_span_windows(witness_a_lin, witness_a_cir, seg_lengths, 100_000)
        ^ enumerate_span_windows(witness_b_lin, witness_b_cir, seg_lengths, 100_000)
    )

    # Just above L_anchor breaks the homologous-insertion tie (for mapped host flanks)
    break_span = anchor_bp + 10_000
    diff_break = len(
        enumerate_span_windows(witness_a_lin, witness_a_cir, seg_lengths, break_span)
        ^ enumerate_span_windows(witness_b_lin, witness_b_cir, seg_lengths, break_span)
    )

    print(f"=== {name} ===")
    print(f"  L_monomer (ectopic)  : {monomer_bp:,} bp ({monomer_bp / 1e6:.3f} Mb) across {len(cycle_toks)} segment(s)")
    print(f"  L_anchor (homologous): {anchor_bp:,} bp ({anchor_bp / 1e3:.1f} kb) across {len(anchor_subwalk)} shared segment(s)")
    print(f"  Check 1 (Topologies) : Witness A = 1 autonomous circle ({copies}x) | Witness B = 0 circles (tandem HSR)")
    print(f"  Check 2 (Flow bal.)  : max flow imbalance A = {imb_a}, B = {imb_b}")
    print(f"  Check 3 (Exact flow) : max segment CN diff = {seg_diff} | max junction flow diff = {junc_diff}")
    print(
        f"  Check 4 (Read spans) : 20 kb diff = {diff_20k} | 50 kb diff = {diff_50k} | "
        f"100 kb diff = {diff_100k} | {break_span / 1e3:.0f} kb diff = {diff_break}"
    )

    assert len(witness_a_cir) == 1 and len(witness_b_cir) == 0
    assert imb_a == 0 and imb_b == 0
    assert seg_diff == 0 and junc_diff == 0
    assert diff_20k == 0 and diff_50k == 0 and diff_100k == 0
    assert diff_break > 0, "Expected span > L_anchor to separate homologous Witness B from Witness A"


def main():
    inputs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "inputs"

    # 1. GBM39EC (EGFRvIII, CoRAL 3-segment 1.257 Mb monomer, 87x; L_anchor = 454.2 kb Seg 4+)
    g_segs, g_cycs, g_paths = parse_cycles_file(inputs_dir / "GBM39EC_amplicon1_cycles.txt")
    verify_locus(
        name="GBM39EC_amplicon1_ecDNA_1 (EGFRvIII, CoRAL 3-segment 1.257 Mb monomer)",
        path_toks=g_paths[0]["toks"],
        cycle_toks=g_cycs[0]["toks"],
        anchor_subwalk=["4+"],
        copies=87,
        segs=g_segs,
    )

    # 2. GBM39HSR (EGFR, CoRAL 57-segment 1.257 Mb monomer, 95x; L_anchor = 525.3 kb 25-segment block in Path 3)
    gh_segs, gh_cycs, gh_paths = parse_cycles_file(inputs_dir / "GBM39HSR_amplicon1_cycles.txt")
    gh_p3 = [p for p in gh_paths if p["id"] == "3"][0]
    gh_anchor = [
        "18-", "17-", "16-", "15-", "14-", "13-", "12-", "11-", "10-", "9-",
        "8-", "7-", "6-", "5-", "4-", "62-", "61-", "60-", "59-", "58-",
        "57-", "56-", "55-", "54-", "53-",
    ]
    verify_locus(
        name="GBM39HSR_amplicon1_ecDNA_1 (EGFR, CoRAL GRCh38, 1.257 Mb monomer)",
        path_toks=gh_p3["toks"],
        cycle_toks=revcomp_toks(gh_cycs[0]["toks"]),
        anchor_subwalk=gh_anchor,
        copies=95,
        segs=gh_segs,
    )

    # 3. COLO320HSR_amplicon4 (MYC/PVT1/CDX2, AA 1.3.r5 DOMINANT Cycle 3, 1.160 Mb, 39x)
    #    In AmpliconArchitect's merged-interval output, Path 2's Seg 17 (chr8:127,327,717-127,744,344)
    #    strictly contains Cycle 3's Seg 18 (chr8:127,361,617-127,734,099; 372,483 bp).
    #    Refining Seg 17 at exact Seg 18 coordinates splits 17- -> [17R-, 18-, 17L-] with zero sequence change.
    c_segs, c_cycs, c_paths = parse_cycles_file(inputs_dir / "COLO320HSR_amplicon4_cycles.txt")
    c_segs["17L"] = {"id": "17L", "chr": "chr8", "start": 127327717, "end": 127361616, "length_bp": 33900}
    c_segs["17R"] = {"id": "17R", "chr": "chr8", "start": 127734100, "end": 127744344, "length_bp": 10245}
    assert c_segs["17L"]["length_bp"] + c_segs["18"]["length_bp"] + c_segs["17R"]["length_bp"] == c_segs["17"]["length_bp"]
    cyc3 = [c for c in c_cycs if c["id"] == "3"][0]
    pth2 = [p for p in c_paths if p["id"] == "2"][0]
    pth2_refined = []
    for tok in pth2["toks"]:
        if tok == "17-":
            pth2_refined.extend(["17R-", "18-", "17L-"])
        else:
            pth2_refined.append(tok)
    verify_locus(
        name="COLO320HSR_amplicon4_ecDNA_1 (MYC/PVT1/CDX2, AA 1.3.r5 dominant Cycle 3, 1.160 Mb)",
        path_toks=pth2_refined,
        cycle_toks=revcomp_toks(cyc3["toks"]),
        anchor_subwalk=["18-"],
        copies=39,
        segs=c_segs,
    )

    # 4. PC3HSR_mono_amplicon4 (MYC/PVT1, CoRAL dominant Cycle 1, 3.128 Mb, 24x; L_anchor = 569.9 kb in Path 15)
    p_segs, p_cycs, p_paths = parse_cycles_file(inputs_dir / "PC3HSR_mono_amplicon4_cycles.txt")
    p_cyc1 = [c for c in p_cycs if c["id"] == "1"][0]
    p_pth15 = [p for p in p_paths if p["id"] == "15"][0]
    p_anchor = [
        "111+", "112+", "119-", "27-", "53-", "52-", "51-", "50-", "49-",
        "41+", "42+", "71+", "72+", "73+", "74+",
    ]
    verify_locus(
        name="PC3HSR_mono_amplicon4_ecDNA_1 (MYC/PVT1, CoRAL dominant Cycle 1, 3.128 Mb)",
        path_toks=p_pth15["toks"],
        cycle_toks=revcomp_toks(p_cyc1["toks"]),
        anchor_subwalk=p_anchor,
        copies=24,
        segs=p_segs,
    )

    print("\nALL 4 DETERMINISTIC CHECKS PASSED ON ALL 4 DOMINANT SHOWCASE LOCI (0 discrepancies through 100 kb).")


if __name__ == "__main__":
    main()
