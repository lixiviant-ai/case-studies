"""Local membership check for MANE v1.5. Use the full Select list or the HG002 study policy."""

import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SUMMARY = "MANE.GRCh38.v1.5.summary.txt.gz"
PIN = "d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c"
EXCLUSIONS = "a41d7384510bc5d7373dcc597ad6f2c1775a3c47e084eaada8cd8916bac61921"
FIELDS = ("#NCBI_GeneID", "RefSeq_nuc", "Ensembl_nuc")
PATTERNS = (r"GeneID:[1-9][0-9]*", r"N[MR]_[0-9]+\.[0-9]+", r"ENST[0-9]+\.[0-9]+")


def pinned(data, digest, name):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"{name} is not the expected version. Check the bytes and line endings.")
    return data


def reference(summary, policy="select", fetch=False):
    if summary.is_file():
        data = summary.read_bytes()
    elif fetch:
        url = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/" + SUMMARY
        with urllib.request.urlopen(url, timeout=60) as f:
            data = pinned(f.read(1115289), PIN, SUMMARY)
        summary.parent.mkdir(parents=True, exist_ok=True)
        summary.write_bytes(data)
    else:
        raise ValueError("Missing pinned summary. Use --fetch or provide --summary with its path.")
    raw = gzip.decompress(pinned(data, PIN, SUMMARY)).decode("utf-8")
    df = csv.DictReader(io.StringIO(raw), delimiter="\t")
    target = {r[FIELDS[0]]: (r[FIELDS[1]], r[FIELDS[2]]) for r in df if r["MANE_status"] == "MANE Select"}
    if len(target) != 19363:
        raise ValueError("Reference key count")
    if policy == "hg002":
        f = ROOT / "tables" / "exclusions.csv"
        # Ignore newline conversion by Git on Windows when verifying this generated text table.
        b = pinned(f.read_bytes().replace(b"\r\n", b"\n"), EXCLUSIONS, f.name)
        for r in csv.DictReader(io.StringIO(b.decode("utf-8"))):
            if target.pop(r[FIELDS[0]]) != (r[FIELDS[1]], r[FIELDS[2]]):
                raise ValueError("Invalid exclusion")
        if len(target) != 19228:
            raise ValueError("HG002 policy key count")
    return target


def parse(path):
    data = {}
    with path.open("r", encoding="utf-8-sig", newline="") as src:
        rows = csv.DictReader(src, delimiter="," if path.suffix.lower() == ".csv" else "\t", strict=True)
        h = rows.fieldnames or []
        if len(h) != len(set(h)) or not set(FIELDS) <= set(h):
            raise ValueError("Use unique headers including " + ", ".join(FIELDS))
        for r in rows:
            if None in r or None in r.values():
                raise ValueError(f"Ragged table on line {rows.line_num}")
            k, a, b = (r[key] for key in FIELDS)
            for col, pat, val in zip(FIELDS, PATTERNS, (k, a, b)):
                if not re.fullmatch(pat, val):
                    raise ValueError(f"Invalid or unversioned {col} on line {rows.line_num}")
            if k in data:
                raise ValueError(
                    f"Duplicate {k} on line {rows.line_num}. This check requires one row per gene."
                )
            data[k] = (a, b)
    if not data:
        raise ValueError("No candidate records")
    return data


def diff(expected, observed):
    rows = []
    for k in sorted(expected.keys() | observed.keys()):
        if k not in expected:
            reason = "unexpected"
        elif k not in observed:
            reason = "missing"
        elif expected[k] != observed[k]:
            reason = "different_accession_pair"
        else:
            continue
        rows.append((reason, k, *expected.get(k, ("", "")), *observed.get(k, ("", ""))))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "candidate", type=Path, help="CSV or tab-separated text, one versioned transcript pair per gene"
    )
    p.add_argument("--summary", type=Path, default=ROOT / "cache" / SUMMARY)
    p.add_argument("--policy", choices=["select", "hg002"], default="select")
    p.add_argument(
        "--fetch", action="store_true", help="Download the public 1.1 MB NCBI summary only when absent"
    )
    p.add_argument(
        "--report", type=Path, help="Create a new TSV of all differences. Existing files are protected."
    )
    args = p.parse_args()
    try:
        if args.candidate.resolve() == args.summary.resolve():
            raise ValueError("Choose a separate candidate file")
        observed = parse(args.candidate)
        expected = reference(args.summary, args.policy, args.fetch)
        issues = diff(expected, observed)
        if args.report:
            with args.report.open("x", encoding="utf-8", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(
                    (
                        "reason",
                        "gene_id",
                        "expected_refseq",
                        "expected_enst",
                        "observed_refseq",
                        "observed_enst",
                    )
                )
                w.writerows(issues)
        print(
            f"Policy {args.policy} | expected {len(expected)} | received {len(observed)} | differing gene IDs {len(issues)}"
        )
        for row in issues[:5]:
            print(*row, sep="\t")
        if len(issues) > 5:
            print("Showing first five only. Use --report with a new filename for the complete list.")
        if not issues:
            print("Versioned membership agrees. This check does not inspect the models or allele effects.")
        return int(bool(issues))
    except (OSError, ValueError, csv.Error) as e:
        print(f"Input or file error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
