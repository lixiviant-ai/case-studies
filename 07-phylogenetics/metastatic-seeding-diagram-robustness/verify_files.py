"""Standalone offline verifier for the metastatic-seeding-diagram-robustness companion.

Standard library only; no network calls, API keys, or third-party packages required.
Verifies:
  1. SHA256SUMS.txt and sha256_manifest.json integrity and mutual consistency.
  2. Regeneration parity of check_counts.py and two_examples.py across all 12 offline CSVs.
  3. Cross-table parity of tables/workflow_verification_summary.csv against source/counts.csv,
     tables/two_tree_counts.csv, and tables/two_tree_directions.csv.
  4. Figure manifest integrity (audit == [], rendered file hashes, and input table hashes).
"""
from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifests() -> dict[str, str]:
    sums_path = ROOT / "SHA256SUMS.txt"
    json_path = ROOT / "sha256_manifest.json"
    if not sums_path.is_file() or not json_path.is_file():
        raise SystemExit("Missing SHA256SUMS.txt or sha256_manifest.json")

    sums_map: dict[str, str] = {}
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, rel = line.split("  ", 1)
        path = (ROOT / rel).resolve()
        if not path.is_relative_to(ROOT) or rel in sums_map:
            raise SystemExit(f"Invalid or duplicate SHA256SUMS.txt entry: {rel}")
        if not path.is_file():
            raise SystemExit(f"Missing file listed in SHA256SUMS.txt: {rel}")
        actual = sha256_file(path)
        if actual != digest:
            raise SystemExit(f"SHA-256 mismatch for {rel}: expected {digest}, got {actual}")
        sums_map[rel] = digest

    manifest = json.loads(json_path.read_text(encoding="utf-8"))
    json_map = manifest.get("files", {})
    if json_map != sums_map:
        only_sums = sorted(set(sums_map) - set(json_map))
        only_json = sorted(set(json_map) - set(sums_map))
        raise SystemExit(
            f"SHA256SUMS.txt vs sha256_manifest.json mismatch (only_sums={only_sums}, only_json={only_json})"
        )
    print(f"[PASS] Manifests verified: {len(sums_map)} files match SHA256SUMS.txt and sha256_manifest.json.")
    return sums_map


def verify_offline_scripts(expected_hashes: dict[str, str]) -> None:
    for script in ("check_counts.py", "two_examples.py"):
        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / script)],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            encoding="utf-8",
            check=True,
        )
        for line in proc.stdout.strip().splitlines():
            print(f"  [{script}] {line}")

    drifted = []
    for rel, expected in expected_hashes.items():
        if rel.startswith("tables/") and rel != "tables/workflow_verification_summary.csv":
            actual = sha256_file(ROOT / rel)
            if actual != expected:
                drifted.append(rel)
    if drifted:
        raise SystemExit(f"Regenerated table hash drift: {', '.join(drifted)}")
    print("[PASS] check_counts.py and two_examples.py regenerated all 12 offline tables with zero hash drift.")


def verify_workflow_summary_parity() -> None:
    with (ROOT / "source" / "counts.csv").open(encoding="utf-8", newline="") as fh:
        counts_by_clone = {r["clone"]: r for r in csv.DictReader(fh)}
    with (ROOT / "tables" / "two_tree_counts.csv").open(encoding="utf-8", newline="") as fh:
        tt_counts = {(r["clone"], int(r["maximum_cost"])): r for r in csv.DictReader(fh)}
    with (ROOT / "tables" / "two_tree_directions.csv").open(encoding="utf-8", newline="") as fh:
        tt_dirs: dict[tuple[str, int, str], list[str]] = {}
        for r in csv.DictReader(fh):
            key = (r["clone"], int(r["maximum_cost"]), r["classification"])
            tt_dirs.setdefault(key, []).append(f"{r['origin']}->{r['destination']}")

    with (ROOT / "tables" / "workflow_verification_summary.csv").open(encoding="utf-8", newline="") as fh:
        wf_rows = list(csv.DictReader(fh))

    if len(wf_rows) != 4:
        raise SystemExit(f"Expected 4 rows in workflow_verification_summary.csv, got {len(wf_rows)}")

    for row in wf_rows:
        clone = row["clone"]
        delta = int(row["budget_delta"])
        max_moves = int(row["max_moves"])
        src = counts_by_clone[clone]
        ttc = tt_counts[(clone, max_moves)]

        assert int(src["refined_min"]) + delta == max_moves, f"max_moves mismatch for {clone} delta={delta}"
        assert int(row["assessed_pairs"]) == int(src[f"assessed_{delta}"]), f"assessed mismatch for {clone}"
        assert int(row["required_count"]) == int(src[f"required_{delta}"]) == int(ttc["required"])
        assert int(row["optional_count"]) == int(src[f"optional_{delta}"]) == int(ttc["optional"])
        assert int(row["excluded_count"]) == int(src[f"excluded_{delta}"]) == int(ttc["excluded"])

        expected_req = ";".join(sorted(tt_dirs.get((clone, max_moves, "required"), [])))
        expected_exc = ";".join(sorted(tt_dirs.get((clone, max_moves, "excluded"), [])))
        assert row["required_directions"] == expected_req, f"required_directions mismatch for {clone} {max_moves}"
        assert row["excluded_directions"] == expected_exc, f"excluded_directions mismatch for {clone} {max_moves}"
        assert row["matches_published_csv"] == "true" and row["matches_two_examples"] == "true"

    print(f"[PASS] workflow_verification_summary.csv parity verified across {len(wf_rows)}/4 rows.")


def verify_figure_manifests() -> None:
    fig_dir = ROOT / "figures"
    manifests = sorted(fig_dir.glob("*.json"))
    if len(manifests) < 2:
        raise SystemExit(f"Expected at least 2 figure manifests in figures/, found {len(manifests)}")

    table_lookup: dict[str, Path] = {}
    for folder in (ROOT / "tables", ROOT / "source"):
        for p in folder.glob("*"):
            if p.is_file():
                table_lookup[p.name] = p

    for mf in manifests:
        data = json.loads(mf.read_text(encoding="utf-8"))
        if data.get("audit") != []:
            raise SystemExit(f"Figure manifest {mf.name} has non-empty audit: {data.get('audit')}")
        for fname, digest in data.get("files", {}).items():
            fpath = fig_dir / fname
            if not fpath.is_file() or sha256_file(fpath) != digest:
                raise SystemExit(f"Figure file hash mismatch in {mf.name}: {fname}")
        for iname, digest in data.get("inputs", {}).items():
            ipath = table_lookup.get(iname)
            if ipath is None or sha256_file(ipath) != digest:
                raise SystemExit(f"Figure input hash mismatch in {mf.name}: {iname}")
    print(f"[PASS] Figure manifests verified ({len(manifests)} figures, audit == [], all file & input hashes match).")


def main() -> None:
    expected = verify_manifests()
    verify_offline_scripts(expected)
    verify_workflow_summary_parity()
    verify_figure_manifests()
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
