#!/usr/bin/env python3
"""Zero-Dependency Verification of Circular ecDNA vs. Chromosomal HSR Topology Ties.

Uses Python 3 standard library only (zero external packages, zero Lixiviant account).
Reads frozen public AmpliconRepository (CC BY 4.0) cycle files in ./inputs/ and checks:

1. Input SHA-256 Integrity:
   Verifies every frozen file against inputs/MANIFEST_PUBLIC_SOURCES.tsv.

2. Four Dominant Showcase Cyclic Ties (GRCh38):
   - GBM39EC (EGFRvIII, CoRAL 3-segment 1.257 Mb monomer, 87x; L_anchor = 454.2 kb)
   - GBM39HSR (EGFR, CoRAL 57-segment 1.257 Mb monomer, 95x; L_anchor = 525.3 kb)
   - COLO320HSR (MYC/PVT1/CDX2, AA 1.3.r5 dominant Cycle 3, 1.160 Mb, 39x; L_anchor = 372.5 kb)
   - PC3HSR_mono (MYC/PVT1, CoRAL dominant Cycle 1, 3.128 Mb, 24x; L_anchor = 569.9 kb)
   On each locus, builds Topology A (1 autonomous circular ecDNA + chromosomal backbone)
   and Topology B (0 circles; tandem chromosomal HSR walk spliced along the shared anchor),
   verifying:
     - Flow imbalance = 0 at every interior segment boundary
     - Segment copy-number diff = 0 and breakpoint junction flow diff = 0
     - Subwalk signature diff = 0 at 150 bp, 20 kb, 50 kb, and 100 kb spans
     - Immediate separation (diff > 0) immediately above L_anchor.

3. Positive Controls (Decisive Non-Tie Outcomes):
   - Short-monomer span resolution: HCC827_amplicon2 (CoRAL Cycle 1, 6,505 bp):
     tied at 150 bp short-read WGS (diff = 0), cleanly resolved at 20 kb / 50 kb / 100 kb (diff > 0).
   - Isolated-circle forced circularity: pure circular topology with 0 linear chromosomal paths
     (no boundary end-markers '^'/'$' present -> 0-circle linear realization impossible -> Forced circular).

4. Negative / Null Controls (Strictly Acyclic Exclusions) & Open-Path Loop Audit:
   - COLO320HSR_amplicon1 (AA Linear, 0 closed cycles, 0 repeated segments -> Excluded (strictly acyclic))
   - BT474_amplicon1 (CoRAL Linear, 0 closed cycles, 0 repeated segments -> Excluded (strictly acyclic))
   - PC3HSR_mono_amplicon7 (CoRAL, labeled ecDNA by AmpliconClassifier: 0 explicit closed cycles,
     yet Path 1 contains an embedded 68,205 bp same-orientation self-loop 3- -> ... -> 3-).
"""

from collections import Counter
import csv
import hashlib
from pathlib import Path
import sys


def verify_input_manifest(inputs_dir: Path) -> int:
    manifest_path = inputs_dir / "MANIFEST_PUBLIC_SOURCES.tsv"
    assert manifest_path.is_file(), f"Missing manifest: {manifest_path}"
    checked = 0
    with open(manifest_path, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rel = row["file"]
            fpath = inputs_dir.parent / rel if rel.startswith("inputs/") else inputs_dir / rel
            assert fpath.is_file(), f"Missing frozen input: {fpath}"
            actual = hashlib.sha256(fpath.read_bytes()).hexdigest()
            assert actual == row["sha256"], f"SHA-256 mismatch for {rel}: {actual} != {row['sha256']}"
            checked += 1
    print(f"=== Input Integrity: {checked}/{checked} frozen CC BY 4.0 files matched MANIFEST_PUBLIC_SOURCES.tsv SHA-256 ===")
    return checked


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
    """Build Topology B (0-circle chromosomal tandem HSR walk) by splicing `copies` tandem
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


def verify_cyclic_tie(name, path_toks, cycle_toks, anchor_subwalk, copies, segs, expect_resolved_at_20k=False):
    monomer_bp = sum(segs[t[:-1]]["length_bp"] for t in cycle_toks)
    anchor_bp = sum(segs[t[:-1]]["length_bp"] for t in anchor_subwalk)
    seg_lengths = {sid: info["length_bp"] for sid, info in segs.items()}

    # Topology A: Chromosomal backbone (1 copy) + detached circular ecDNA (`copies` copies)
    topo_a_lin = [(path_toks, 1)]
    topo_a_cir = [(cycle_toks, copies)]

    # Topology B: Single connected chromosomal tandem HSR walk (0 autonomous circles)
    hsr_walk = splice_cycle_into_path(path_toks, cycle_toks, anchor_subwalk, copies)
    topo_b_lin = [(hsr_walk, 1)]
    topo_b_cir = []

    seg_a, junc_a, imb_a = count_segments_and_junctions(topo_a_lin, topo_a_cir)
    seg_b, junc_b, imb_b = count_segments_and_junctions(topo_b_lin, topo_b_cir)

    seg_diff = max(abs(seg_a[k] - seg_b[k]) for k in set(seg_a) | set(seg_b))
    junc_diff = max(abs(junc_a[k] - junc_b[k]) for k in set(junc_a) | set(junc_b))

    diff_150 = len(
        enumerate_span_windows(topo_a_lin, topo_a_cir, seg_lengths, 150)
        ^ enumerate_span_windows(topo_b_lin, topo_b_cir, seg_lengths, 150)
    )
    diff_20k = len(
        enumerate_span_windows(topo_a_lin, topo_a_cir, seg_lengths, 20_000)
        ^ enumerate_span_windows(topo_b_lin, topo_b_cir, seg_lengths, 20_000)
    )
    diff_50k = len(
        enumerate_span_windows(topo_a_lin, topo_a_cir, seg_lengths, 50_000)
        ^ enumerate_span_windows(topo_b_lin, topo_b_cir, seg_lengths, 50_000)
    )
    diff_100k = len(
        enumerate_span_windows(topo_a_lin, topo_a_cir, seg_lengths, 100_000)
        ^ enumerate_span_windows(topo_b_lin, topo_b_cir, seg_lengths, 100_000)
    )

    break_span = anchor_bp + 10_000
    diff_break = len(
        enumerate_span_windows(topo_a_lin, topo_a_cir, seg_lengths, break_span)
        ^ enumerate_span_windows(topo_b_lin, topo_b_cir, seg_lengths, break_span)
    )

    print(f"=== {name} ===")
    print(f"  L_monomer (ectopic)  : {monomer_bp:,} bp ({monomer_bp / 1e6:.3f} Mb) across {len(cycle_toks)} segment(s)")
    print(f"  L_anchor (homologous): {anchor_bp:,} bp ({anchor_bp / 1e3:.1f} kb) across {len(anchor_subwalk)} shared segment(s)")
    print(f"  Check 1 (Topologies) : Topology A = 1 autonomous circle ({copies}x) | Topology B = 0 circles (tandem HSR)")
    print(f"  Check 2 (Flow bal.)  : max flow imbalance A = {imb_a}, B = {imb_b}")
    print(f"  Check 3 (Exact flow) : max segment CN diff = {seg_diff} | max junction flow diff = {junc_diff}")
    print(
        f"  Check 4 (Read spans) : 150 bp diff = {diff_150} | 20 kb diff = {diff_20k} | 50 kb diff = {diff_50k} | "
        f"100 kb diff = {diff_100k} | {break_span / 1e3:.1f} kb diff = {diff_break}"
    )

    assert len(topo_a_cir) == 1 and len(topo_b_cir) == 0
    assert imb_a == 0 and imb_b == 0
    assert seg_diff == 0 and junc_diff == 0
    assert diff_150 == 0
    if expect_resolved_at_20k:
        assert diff_20k > 0 and diff_50k > 0 and diff_100k > 0, "Expected short-monomer positive control to resolve at >=20 kb"
    else:
        assert diff_20k == 0 and diff_50k == 0 and diff_100k == 0
        assert diff_break > 0, "Expected span > L_anchor to separate homologous Topology B from Topology A"


def verify_isolated_circle_positive_control(inputs_dir: Path):
    """Verify that a pure closed-cycle decomposition with zero open linear paths (e.g. GBM39_AA_hg19
    AmpliconArchitect cycle-only decomposition, project 6af25db03dbb2718e0630ffa) has balanced
    circular flow and zero linear boundary endpoints, forcing circularity under complete windows."""
    segs, cycs, paths = parse_cycles_file(inputs_dir / "GBM39_AA_hg19_amplicon1_cycles.txt")
    assert len(cycs) == 2 and len(paths) == 0, f"Expected 2 closed cycles and 0 open paths, got {len(cycs)}, {len(paths)}"
    dom = [c for c in cycs if c["id"] == "1"][0]
    seg_c, junc_c, imb = count_segments_and_junctions([], [(dom["toks"], 1)])
    # Every segment has in-degree == out-degree == 1 and zero open linear walks -> 0-circle realization impossible
    assert imb == 0 and len(seg_c) == 3 and len(junc_c) == 3
    mon_bp = sum(segs[t[:-1]]["length_bp"] for t in dom["toks"])
    print(
        f"=== Positive Control (Isolated Cycle-Only Decomposition): GBM39_AA_hg19 Cycle 1 "
        f"({mon_bp:,} bp, {len(dom['toks'])} segs, 0 open paths, imbalance = {imb}) -> Forced circular ==="
    )


def verify_strictly_acyclic_control(inputs_dir: Path, filename: str, label: str):
    segs, cycs, paths = parse_cycles_file(inputs_dir / filename)
    assert len(cycs) == 0, f"Expected 0 closed cycles in {filename}, found {len(cycs)}"
    assert len(paths) >= 1, f"Expected >=1 open linear path in {filename}"
    for p in paths:
        sids = [t[:-1] for t in p["toks"]]
        assert len(sids) == len(set(sids)), f"Unexpected repeated segment in strictly acyclic control {filename}: {p['toks']}"
    print(
        f"=== Negative Control (Strictly Acyclic Excluded): {label} ({filename}) -> "
        f"closed_cycles = {len(cycs)}, open_paths = {len(paths)}, repeated_segments = 0 -> Excluded (strictly acyclic) ==="
    )


def verify_pc3hsr_amp7_embedded_loop(inputs_dir: Path):
    """Verify PC3HSR_mono_amplicon7: 0 explicit closed cycles in CoRAL cycles.txt, yet full untruncated
    Path 1 contains an embedded same-orientation self-loop (3- -> 2- -> 15- -> 14- -> 13- -> 12- -> 3-, 68,205 bp)."""
    segs, cycs, paths = parse_cycles_file(inputs_dir / "PC3HSR_mono_amplicon7_cycles.txt")
    assert len(cycs) == 0, f"Expected 0 explicit closed cycles, found {len(cycs)}"
    p1 = [p for p in paths if p["id"] == "1"][0]["toks"]
    idx1 = p1.index("3-")
    idx2 = p1.index("3-", idx1 + 1)
    loop_toks = p1[idx1:idx2]
    loop_bp = sum(segs[t[:-1]]["length_bp"] for t in loop_toks)
    assert loop_toks == ["3-", "2-", "15-", "14-", "13-", "12-"], f"Unexpected loop: {loop_toks}"
    assert loop_bp == 68_205, f"Unexpected loop length: {loop_bp}"
    print(
        f"=== Open-Path Loop Audit: PC3HSR_mono_amplicon7 -> explicit_cycles = 0, "
        f"embedded same-orientation loop in Path 1 = {' -> '.join(loop_toks)} -> 3- ({loop_bp:,} bp) ==="
    )


def main():
    inputs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "inputs"

    # 0. Verify SHA-256 digests of all frozen public CC BY 4.0 inputs
    n_files = verify_input_manifest(inputs_dir)

    # 1. GBM39EC (EGFRvIII, CoRAL 3-segment 1.257 Mb monomer, 87x; L_anchor = 454.2 kb Seg 4+)
    g_segs, g_cycs, g_paths = parse_cycles_file(inputs_dir / "GBM39EC_amplicon1_cycles.txt")
    verify_cyclic_tie(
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
    verify_cyclic_tie(
        name="GBM39HSR_amplicon1_ecDNA_1 (EGFR, CoRAL GRCh38, 1.257 Mb monomer)",
        path_toks=gh_p3["toks"],
        cycle_toks=revcomp_toks(gh_cycs[0]["toks"]),
        anchor_subwalk=gh_anchor,
        copies=95,
        segs=gh_segs,
    )

    # 3. COLO320HSR_amplicon4 (MYC/PVT1/CDX2, AA 1.3.r5 dominant Cycle 3, 1.160 Mb, 39x)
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
    verify_cyclic_tie(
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
    verify_cyclic_tie(
        name="PC3HSR_mono_amplicon4_ecDNA_1 (MYC/PVT1, CoRAL dominant Cycle 1, 3.128 Mb)",
        path_toks=p_pth15["toks"],
        cycle_toks=revcomp_toks(p_cyc1["toks"]),
        anchor_subwalk=p_anchor,
        copies=24,
        segs=p_segs,
    )

    # 5. Positive control (short-monomer long-read resolution): HCC827_amplicon2 Cycle 1 (6,505 bp)
    h_segs, h_cycs, h_paths = parse_cycles_file(inputs_dir / "HCC827_amplicon2_cycles.txt")
    h_cyc1 = [c for c in h_cycs if c["id"] == "1"][0]
    h_pth13 = [p for p in h_paths if p["id"] == "13"][0]
    verify_cyclic_tie(
        name="Positive Control (Short-Monomer Resolution): HCC827_amplicon2 Cycle 1 (CoRAL, 6.5 kb)",
        path_toks=h_pth13["toks"],
        cycle_toks=h_cyc1["toks"],
        anchor_subwalk=["89+", "90+"],
        copies=10,
        segs=h_segs,
        expect_resolved_at_20k=True,
    )

    # 6. Positive control (isolated cycle-only decomposition, 0 open paths): GBM39_AA_hg19 Cycle 1
    verify_isolated_circle_positive_control(inputs_dir)

    # 7. Negative / null controls (strictly acyclic: 0 closed cycles, 0 repeated segments)
    verify_strictly_acyclic_control(inputs_dir, "COLO320HSR_amplicon1_cycles.txt", "COLO320HSR_amplicon1 (AA Linear)")
    verify_strictly_acyclic_control(inputs_dir, "BT474_amplicon1_cycles.txt", "BT474_amplicon1 (CoRAL Linear)")

    # 8. Open-path embedded-loop audit (PC3HSR_mono_amplicon7)
    verify_pc3hsr_amp7_embedded_loop(inputs_dir)

    print(
        f"\nALL DETERMINISTIC CHECKS PASSED ({n_files}/{n_files} input SHA-256 verified; "
        "4/4 showcase ties = 0 diff through 100 kb; 2/2 positive controls decisive; "
        "2/2 strictly acyclic controls excluded; 1/1 open-path embedded loop verified)."
    )


if __name__ == "__main__":
    main()
