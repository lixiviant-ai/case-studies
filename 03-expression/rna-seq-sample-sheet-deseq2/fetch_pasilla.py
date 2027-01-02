"""Fetch the pinned pasilla source files on demand and verify their SHA-256 hashes.

Standard library only (Python 3.10+). We fetch the pinned source files on demand and verify
their hashes into raw/, and optionally run replay.py (--replay) to rebuild derived count
matrices and results/. Source: Brooks et al. (2011) via Huber & Reyes bioc/pasilla v1.43.0 (LGPL).
"""
from __future__ import annotations

import argparse
import hashlib
import sys
import urllib.request
from pathlib import Path

BASE = Path(__file__).resolve().parent
RAW_DIR = BASE / "raw"
COMMIT = "87f44574a7dfebb18c02655bb60571bf7334edba"
BASE_URL = f"https://raw.githubusercontent.com/bioc/pasilla/{COMMIT}/inst/extdata"

PINS: dict[str, str] = {
    "pasilla_gene_counts.tsv": "ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad",
    "pasilla_sample_annotation.csv": "1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_all(*, force: bool = False) -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    for name, expected in PINS.items():
        dest = RAW_DIR / name
        if dest.is_file() and not force:
            digest = sha256_bytes(dest.read_bytes())
            if digest == expected:
                print(f"[OK] raw/{name} already present and SHA-256 verified ({digest[:12]})")
                continue
        url = f"{BASE_URL}/{name}"
        req = urllib.request.Request(url, headers={"User-Agent": "lixiviant-case-study-fetcher/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            payload = resp.read()
        digest = sha256_bytes(payload)
        if digest != expected:
            raise ValueError(
                f"SHA-256 mismatch for {name}: expected {expected}, got {digest} from {url}"
            )
        dest.write_bytes(payload)
        print(f"[OK] Fetched raw/{name} ({len(payload):,} B, sha256={digest[:12]})")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even if raw/ already contains verified copies.",
    )
    parser.add_argument(
        "--replay",
        action="store_true",
        help="Run replay.py after fetching to rebuild derived count matrices and results/.",
    )
    args = parser.parse_args()
    fetch_all(force=args.force)
    if args.replay:
        sys.path.insert(0, str(BASE))
        import replay

        replay.replay()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
