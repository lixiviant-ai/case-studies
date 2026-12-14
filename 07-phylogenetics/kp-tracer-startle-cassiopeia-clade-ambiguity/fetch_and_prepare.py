#!/usr/bin/env python3
"""Fetch upstream KP-Tracer data (Yang et al., Cell 2022; Zenodo 5847462, CC BY 4.0),
verify pinned checksums, and reproduce the exact complete-observation deduplicated matrices.

Usage:
  python fetch_and_prepare.py --out-dir ./prepared_data
"""
import argparse
import csv
import hashlib
import tarfile
import urllib.request
from collections import defaultdict
from pathlib import Path

ZENODO_URL = "https://zenodo.org/api/records/5847462/files/KPTracer-Data.tar.gz/content"
EXPECTED_MD5 = "353d18a618f60e975089f2d278acaa88"
EXPECTED_SHA256 = "cfb72d1059c854a9a4a044e4af1b3b71bc115ef16d98b801083e3d3b16b1fa97"

AUDITED_15_CLONES = [
    "3432_NT_T2",
    "3433_NT_T2",
    "3435_NT_T6",
    "3451_Lkb1_T1",
    "3457_Apc_T3",
    "3457_Apc_T4",
    "3457_Apc_T4_Fam",
    "3460_Lkb1_T2",
    "3465_Lkb1_T1",
    "3466_Lkb1_T1",
    "3507_Apc_T2",
    "3513_NT_T4",
    "3732_Lkb1_T1",
    "3777_Apc_T2",
    "3777_Apc_T6",
]


def hash_file(path: Path):
    h_md5 = hashlib.md5()
    h_sha = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(4 * 1024 * 1024)
            if not chunk:
                break
            h_md5.update(chunk)
            h_sha.update(chunk)
    return h_md5.hexdigest(), h_sha.hexdigest()


def download_archive(dest: Path):
    if dest.exists():
        md5, sha = hash_file(dest)
        if md5 == EXPECTED_MD5 and sha == EXPECTED_SHA256:
            print(f"[OK] Existing archive verified: {dest}")
            return
        raise ValueError(f"Checksum mismatch on {dest}: md5={md5}, sha256={sha}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {ZENODO_URL} (~1.3 GB)...")
    req = urllib.request.Request(ZENODO_URL, headers={"User-Agent": "lixiviant-case-study-fetch/1.0"})
    with urllib.request.urlopen(req, timeout=300) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(4 * 1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    md5, sha = hash_file(dest)
    assert md5 == EXPECTED_MD5, f"MD5 mismatch: {md5} != {EXPECTED_MD5}"
    assert sha == EXPECTED_SHA256, f"SHA-256 mismatch: {sha} != {EXPECTED_SHA256}"
    print(f"[OK] Downloaded and verified SHA-256={sha}")


def build_complete_profile_matrix(raw_tsv: Path, out_csv: Path):
    with open(raw_tsv, "r", encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t")
        hdr = next(r)
        sites = hdr[1:]
        by_profile = defaultdict(list)
        total_cells = 0
        complete_cells = 0
        for row in r:
            if not row:
                continue
            total_cells += 1
            vals = tuple(-1 if v.strip() in ("", "-", "-1", "NA", "NC", "?") else int(v) for v in row[1:])
            if -1 not in vals:
                complete_cells += 1
                by_profile[vals].append(row[0])
    profiles = sorted(((sorted(cells)[0], vals, len(cells)) for vals, cells in by_profile.items()), key=lambda x: x[0])
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["profile_id"] + sites)
        for rep, vals, _ in profiles:
            w.writerow([rep] + list(vals))
    return total_cells, complete_cells, len(profiles), len(sites)


def main():
    ap = argparse.ArgumentParser(description="Fetch KP-Tracer Zenodo 5847462 and prepare complete-observation matrices.")
    ap.add_argument("--archive", type=Path, default=Path("raw_kptracer/KPTracer-Data.tar.gz"))
    ap.add_argument("--out-dir", type=Path, default=Path("prepared_data"))
    args = ap.parse_args()

    download_archive(args.archive)
    trees_dir = args.out_dir / "raw_trees"
    trees_dir.mkdir(parents=True, exist_ok=True)

    wanted = {f"KPTracer-Data/trees/{cl}_character_matrix.txt" for cl in AUDITED_15_CLONES}
    wanted |= {f"KPTracer-Data/trees/{cl}_priors.pkl" for cl in AUDITED_15_CLONES}
    with tarfile.open(args.archive, "r:gz") as tf:
        for member in tf.getmembers():
            if member.name in wanted:
                src = tf.extractfile(member)
                assert src is not None
                (trees_dir / Path(member.name).name).write_bytes(src.read())

    mat_dir = args.out_dir / "complete_matrices"
    bundled = Path(__file__).resolve().parent / "outputs"
    for cl in AUDITED_15_CLONES:
        raw_p = trees_dir / f"{cl}_character_matrix.txt"
        out_p = mat_dir / f"{cl}_complete_profiles.csv"
        tot, comp, uniq, m = build_complete_profile_matrix(raw_p, out_p)
        print(f"  {cl:17s}: {tot:4d} cells -> {comp:3d} complete cells -> {uniq:2d} unique profiles x {m:2d} sites")
        ref_p = bundled / f"{cl}_complete_profiles.csv"
        if ref_p.exists():
            assert out_p.read_bytes() == ref_p.read_bytes(), f"Mismatch vs bundled {ref_p.name}"
            print(f"    [OK] Matches bundled {ref_p.name} byte-for-byte.")


if __name__ == "__main__":
    main()
