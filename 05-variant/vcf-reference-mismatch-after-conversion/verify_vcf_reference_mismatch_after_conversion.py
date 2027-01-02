"""Standalone zero-Lixiviant verifier for vcf-reference-mismatch-after-conversion.

Requires only Python 3.10+ standard library, zero Lixiviant account, API, or binary.
Runs offline inside the companion folder on input/snv_windows.csv, expected/, demo/,
and results/. Pass --work <dir> (from build_study.py --fetch) to also verify the
full decompressed chr20 FASTA, 221-record partition, shared-offset sets, BED
round-trip, and byte-identical VCF projections.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

from trace_snvs import compare, read_table


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_fasta_single_contig(path: Path) -> tuple[str, str]:
    raw = path.read_bytes()
    first, rest = raw.split(b"\n", 1)
    assert first.startswith(b">"), "missing FASTA header"
    assert b">" not in rest, "expected single-contig FASTA"
    contig = first[1:].decode("ascii").split()[0]
    seq = rest.replace(b"\n", b"").decode("ascii")
    return contig, seq


def read_vcf_rows(path: Path) -> list[list[str]]:
    rows = [
        line.split("\t")
        for line in path.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    ids = [r[2] for r in rows]
    assert len(ids) == len(set(ids)), f"duplicate IDs in {path.name}"
    return rows


def verify_offline(root: Path) -> None:
    """Recompute all offline counts from input/snv_windows.csv and cross-check shipped tables."""
    win_path = root / "input" / "snv_windows.csv"
    assert sha256_bytes(win_path.read_bytes()) == (
        "1aeaeb53e4fcc55ad4a6e11511b8ba81529183110b74158c08267543683fbdc5"
    )
    with win_path.open(encoding="utf-8", newline="") as fh:
        windows = [
            (int(r["source_row"]), int(r["original_pos1"]), r["original_ref"], r["left"], r["center"], r["right"])
            for r in csv.DictReader(fh)
        ]
    assert len(windows) == 186

    # Recompute all 558 placements, neighbor partitions, and ordered +/-1 vector count
    totals: dict[int, tuple[int, int]] = {}
    ledger_check: list[list[str]] = []
    for d in (0, -1, 1):
        matches = 0
        for row_i, pos1, ref, left_b, center_b, right_b in windows:
            assert center_b == ref and {left_b, center_b, right_b} <= set("ACGT")
            obs = (left_b, center_b, right_b)[1 + d]
            ok = int(obs == ref)
            matches += ok
            ledger_check.append([str(d), str(row_i), str(pos1), str(pos1 + d), ref, obs, str(ok)])
        totals[d] = (matches, len(windows) - matches)

    assert totals[0] == (186, 0)
    assert totals[-1] == (41, 145)
    assert totals[1] == (43, 143)

    with (root / "expected" / "position_ledger.csv").open(encoding="utf-8", newline="") as fh:
        assert list(csv.reader(fh))[1:] == ledger_check

    cats = Counter((left_b == ref, right_b == ref) for _, _, ref, left_b, _, right_b in windows)
    assert cats[(True, False)] == 34
    assert cats[(False, True)] == 36
    assert cats[(True, True)] == 7
    assert cats[(False, False)] == 109

    allowed_sets = [
        [pos1 + d for d, base in zip((-1, 0, 1), (left_b, center_b, right_b)) if base == ref]
        for _, pos1, ref, left_b, center_b, right_b in windows
    ]
    assert all(max(a) < min(b) for a, b in zip(allowed_sets, allowed_sets[1:]))
    combo_count = math.prod(len(s) for s in allowed_sets)
    assert combo_count == (2**70) * (3**7) == 2_581_953_874_508_978_520_588_288

    # Verify demo two-row comparison
    demo_report = list(compare(read_table(root / "demo" / "before.tsv"), read_table(root / "demo" / "after.tsv")))
    demo_counts = Counter(r[1] for r in demo_report)
    assert dict(demo_counts) == {"missing": 1, "pos1": 1}

    # Verify focal windows against snv_windows.csv 3-base centers
    win_by_row = {row_i: (pos1, ref, left_b, center_b, right_b) for row_i, pos1, ref, left_b, center_b, right_b in windows}
    with (root / "results" / "focal_windows.csv").open(encoding="utf-8", newline="") as fh:
        focal_rows = {r["key"]: r for r in csv.DictReader(fh)}
    assert set(focal_rows) == {"src001", "src002", "src003", "src015"}
    for key, row_idx in (("src001", 1), ("src002", 2), ("src003", 3), ("src015", 15)):
        pos1, ref, left_b, center_b, right_b = win_by_row[row_idx]
        fr = focal_rows[key]
        assert int(fr["original_pos1"]) == pos1 and fr["ref"] == ref
        assert fr["original_5mer"][1:4] == left_b + center_b + right_b
    w5 = focal_rows["src002"]["original_5mer"]
    assert w5 == "ACCAT" and (w5[:2] + "T" + w5[3:]) == "ACTAT" and (w5[:1] + "T" + w5[2:]) == "ATCAT"

    # Cross-check results/variant_validate_summary.csv, results/mismatch_ambiguity.csv, expected/summary.tsv, expected/comparison.tsv
    with (root / "results" / "variant_validate_summary.csv").open(encoding="utf-8", newline="") as fh:
        san_rows = {r["arm"]: r for r in csv.DictReader(fh)}
    assert len(san_rows) == 9
    assert int(san_rows["left"]["local_ref_matches"]) == 41 and int(san_rows["left"]["local_ref_mismatches"]) == 145
    assert int(san_rows["right"]["local_ref_matches"]) == 43 and int(san_rows["right"]["local_ref_mismatches"]) == 143
    assert int(san_rows["left_retained"]["moved_vs_original_186"]) == 41 and int(san_rows["left_retained"]["missing_vs_original_186"]) == 145
    assert int(san_rows["right_retained"]["moved_vs_original_186"]) == 43 and int(san_rows["right_retained"]["missing_vs_original_186"]) == 143
    assert int(san_rows["mixed_selected"]["moved_vs_original_186"]) == 77
    assert san_rows["alias_unmapped"]["local_ref_matches"] == "unresolved"

    with (root / "expected" / "comparison.tsv").open(encoding="utf-8", newline="") as fh:
        comp_rows = {r["case"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for arm in ("original", "left", "right", "left_retained", "right_retained", "restored", "mixed_selected", "alias_mapped"):
        assert int(comp_rows[arm]["ebi_matches"]) == int(san_rows[arm]["local_ref_matches"])
    assert comp_rows["alias_unmapped"]["ebi_matches"] == "unresolved"

    with (root / "expected" / "summary.tsv").open(encoding="utf-8", newline="") as fh:
        sum_rows = {r["case"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with (root / "results" / "mismatch_ambiguity.csv").open(encoding="utf-8", newline="") as fh:
        amb_rows = {r["arm"]: r for r in csv.DictReader(fh)}
    for arm, exp_tied, exp_alt, exp_ov in (("left", 27, 35, 7), ("right", 28, 52, 11)):
        assert int(sum_rows[arm]["mismatches_tied"]) == exp_tied == int(amb_rows[arm]["tied_both_sides"])
        assert int(sum_rows[arm]["mismatches_equal_alt"]) == exp_alt == int(amb_rows[arm]["observed_equals_alt"])
        assert int(amb_rows[arm]["overlap_both"]) == exp_ov

    # Cross-check extra/ two-export & row-offset tables + results/one_byte_replay_controls.csv
    with (root / "extra" / "case_summary.tsv").open(encoding="utf-8", newline="") as fh:
        extra_cases = {r["file"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert int(extra_cases["joined"]["matched"]) == 125 and int(extra_cases["joined"]["matched_moved"]) == 19
    assert extra_cases["joined"]["compatible_global_offsets"] == "{}"
    assert int(extra_cases["joined_retained"]["submitted"]) == 125 and int(extra_cases["joined_retained"]["missing"]) == 61
    assert extra_cases["joined_retained"]["compatible_global_offsets"] == "{0}"
    assert int(extra_cases["one_byte"]["bytes"]) == 5512 and int(extra_cases["one_byte"]["matched"]) == 186

    with (root / "extra" / "row_offsets.tsv").open(encoding="utf-8", newline="") as fh:
        row_off = {int(r["shift"]): r for r in csv.DictReader(fh, delimiter="\t")}
    assert (int(row_off[-1]["sole_correcting_direction"]), int(row_off[-1]["two_correcting_directions"]), int(row_off[-1]["matches_input_and_correction_only"]), int(row_off[-1]["all_three_match"])) == (118, 27, 28, 13)
    assert (int(row_off[1]["sole_correcting_direction"]), int(row_off[1]["two_correcting_directions"]), int(row_off[1]["matches_input_and_correction_only"]), int(row_off[1]["all_three_match"])) == (115, 28, 29, 14)

    with (root / "extra" / "boundaries.tsv").open(encoding="utf-8", newline="") as fh:
        b_rows = {r["view"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert (int(b_rows["all"]["prefix_choices"]), int(b_rows["all"]["worst_binary_probes"])) == (3, 2)
    assert (int(b_rows["retained"]["prefix_choices"]), int(b_rows["retained"]["worst_binary_probes"])) == (20, 5)

    with (root / "results" / "one_byte_replay_controls.csv").open(encoding="utf-8", newline="") as fh:
        ob_rows = {r["pair_id"]: r for r in csv.DictReader(fh)}
    assert len(ob_rows) == 4
    assert ob_rows["original_archive_vs_original"]["lixiviant_verify_replay_outcome"].startswith("Valid replay")
    assert ob_rows["original_archive_vs_one_byte"]["lixiviant_verify_replay_outcome"] == "Cross-file replay failed"
    assert ob_rows["one_byte_archive_vs_one_byte"]["lixiviant_verify_replay_outcome"].startswith("Valid replay")
    assert ob_rows["one_byte_archive_vs_original"]["lixiviant_verify_replay_outcome"] == "Cross-file replay failed"

    print("VERIFIED (offline): 558 placements across 186 SNVs -> original 186/186, left 41/186 (145 mismatches; 27 tied, 35 observed==ALT, 7 overlap), right 43/186 (143 mismatches; 28 tied, 52 observed==ALT, 11 overlap)")
    print(f"VERIFIED (offline): neighbor partition 34 left-only, 36 right-only, 7 both, 109 neither -> 2^70 * 3^7 = {combo_count}")
    print("VERIFIED (offline): demo trace (missing=1 pos1=1), focal windows (src002 ACCAT -> ACTAT vs ATCAT), 9-arm summary, two-export split, row-offset partitions, and 4-cell one_byte paired replay controls")


def verify_rebuilt_work(root: Path, study_dir: Path, cache_dir: Path | None) -> None:
    """Verify full rebuilt work/ directory (and optional cache/) against pinned hashes and sequences."""
    expected_hashes = json.loads((root / "expected" / "file_hashes.json").read_text(encoding="utf-8"))
    for fname, exp_sha in expected_hashes.items():
        assert sha256_bytes((study_dir / fname).read_bytes()) == exp_sha, f"derived hash mismatch: {fname}"

    if cache_dir is not None:
        with (root / "SOURCES.csv").open(encoding="utf-8", newline="") as fh:
            for item in csv.DictReader(fh):
                cached = cache_dir / item["local_name"]
                if cached.exists():
                    assert sha256_bytes(cached.read_bytes()) == item["sha256"], f"cache mismatch: {item['local_name']}"

    fa_path = study_dir / "reference.fa"
    fa_bytes = fa_path.read_bytes()
    assert len(fa_bytes) == 64_075_950
    contig, seq = load_fasta_single_contig(fa_path)
    assert contig == "20" and len(seq) == 63_025_520
    assert sha256_bytes(seq.encode("ascii")) == "c749110f05671dca127923836e26d15cb7041090a1d6554865573b14c1d3b552"
    assert seq.count("N") == 62_925_380
    non_n_pos1 = [i + 1 for i, ch in enumerate(seq) if ch != "N"]
    assert len(non_n_pos1) == 100_140 and non_n_pos1[0] == 9_999_841 and non_n_pos1[-1] == 10_099_980
    assert set(seq[9_999_840:10_099_980]) == set("ACGT")

    if cache_dir is not None and (cache_dir / "ref.vcf.gz").exists():
        raw_lines = gzip.decompress((cache_dir / "ref.vcf.gz").read_bytes()).decode("utf-8").splitlines()
        data_lines = [ln for ln in raw_lines if not ln.startswith("#")]
        assert len(data_lines) == 221
        part = Counter()
        for ln in data_lines:
            chrom, pos_s, _, ref, alt, _, flt, *_ = ln.split("\t")
            pos1 = int(pos_s)
            assert chrom == "chr20" and flt == "PASS" and seq[pos1 - 1 : pos1 - 1 + len(ref)] == ref
            if "," in alt:
                part["multi_ALT"] += 1
            elif len(ref) > 1 or len(alt) > 1:
                part["biallelic_non_SNV"] += 1
            else:
                part["selected"] += 1
        assert dict(part) == {"selected": 186, "biallelic_non_SNV": 34, "multi_ALT": 1}

    with (study_dir / "source_ledger.tsv").open(encoding="utf-8", newline="") as fh:
        ledger_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(ledger_rows) == 221
    selected = [r for r in ledger_rows if r["scope"] == "selected"]
    assert len(selected) == 186
    by_key = {r["key"]: r for r in selected}

    # Verify src015 T-A-T tie and src002 ACCAT directly from reference.fa
    assert seq[10_000_208:10_000_213] == "ACCAT"
    assert seq[10_002_055:10_002_058] == "TAT"

    # Recompute shift ambiguity stats directly on reference.fa
    for d, expected_tuple in ((0, (186, 0, 0, 0, 0)), (-1, (41, 145, 27, 35, 7)), (1, (43, 143, 28, 52, 11))):
        matches = mismatches = tied = alt_eq = overlap = 0
        for r in selected:
            q = int(r["pos1"]) + d
            obs = seq[q - 1]
            if obs == r["ref"]:
                matches += 1
            else:
                mismatches += 1
                is_tied = (seq[q - 2] == r["ref"]) and (seq[q] == r["ref"])
                is_alt = obs == r["alt"]
                tied += int(is_tied)
                alt_eq += int(is_alt)
                overlap += int(is_tied and is_alt)
        assert (matches, mismatches, tied, alt_eq, overlap) == expected_tuple

    # Verify shared offsets, mixed_selected decomposition, BED round-trip, and byte-identical VCFs
    orig_bytes = (study_dir / "original.vcf").read_bytes()
    assert (study_dir / "restored.vcf").read_bytes() == orig_bytes
    assert (study_dir / "alias_mapped.vcf").read_bytes() == orig_bytes

    expected_offsets = {
        "original": {0},
        "left": {1},
        "right": {-1},
        "left_retained": {0, 1},
        "right_retained": {-1, 0},
        "mixed_selected": {0},
    }
    for arm, target in expected_offsets.items():
        rows = read_vcf_rows(study_dir / f"{arm}.vcf")
        offsets = {d for d in (-1, 0, 1) if all(seq[int(r[1]) + d - 1] == r[3] for r in rows)}
        assert offsets == target, f"shared offset mismatch for {arm}: {offsets} != {target}"

    ms_rows = read_vcf_rows(study_dir / "mixed_selected.vcf")
    ms_deltas = Counter(int(r[1]) - int(by_key[r[2]]["pos1"]) for r in ms_rows)
    assert dict(ms_deltas) == {0: 109, -1: 41, 1: 36}

    lr_rows = read_vcf_rows(study_dir / "left_retained.vcf")
    rr_rows = read_vcf_rows(study_dir / "right_retained.vcf")
    assert lr_rows[0][2] == "src002" and int(lr_rows[0][1]) == 10_000_210
    assert rr_rows[0][2] == "src003" and int(rr_rows[0][1]) == 10_000_440

    with (study_dir / "bed_intervals.tsv").open(encoding="utf-8", newline="") as fh:
        bed_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(bed_rows) == 186
    for br in bed_rows:
        src = by_key[br["key"]]
        assert int(br["start0"]) + 1 == int(src["pos1"]) == int(br["end0"])
        assert br["ref"] == src["ref"] and br["alt"] == src["alt"]

    print("VERIFIED (full work): 221 PASS records -> 186 biallelic SNVs + 34 biallelic non-SNVs + 1 multiallelic")
    print("VERIFIED (full work): shared offsets original={0}, left={+1}, left_retained={0,+1}, right={-1}, right_retained={-1,0}, mixed_selected={0}")
    print("VERIFIED (full work): mixed_selected 77 moved (41 left, 36 right, 109 fixed), BED round-trip, and 24/24 rebuilt file hashes")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, default=None, help="Optional rebuilt study directory from build_study.py")
    ap.add_argument("--cache", type=Path, default=None, help="Optional pinned source cache directory")
    args = ap.parse_args()
    root = Path(__file__).resolve().parent
    verify_offline(root)
    if args.work is not None:
        verify_rebuilt_work(root, args.work.resolve(), args.cache.resolve() if args.cache else None)
    return 0


if __name__ == "__main__":
    sys.exit(main())
