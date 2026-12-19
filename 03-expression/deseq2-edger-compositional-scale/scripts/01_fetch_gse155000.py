"""Download all 18 official NCBI GEO GSE155000 raw htseq-count files and verify SHA-256 digests."""
from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "results" / "gse155000_sha256.json"


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch and verify GSE155000 raw count files from NCBI GEO.")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "data" / "raw_gse155000")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    for fname, meta in sorted(manifest.items()):
        dst = args.out_dir / fname
        if not dst.exists():
            print(f"Downloading {fname} ...")
            urllib.request.urlretrieve(meta["url"], dst)
        digest = hashlib.sha256(dst.read_bytes()).hexdigest()
        if digest != meta["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {fname}: got {digest}, expected {meta['sha256']}")
        print(f"[OK] {fname:36s} ({dst.stat().st_size:7,d} bytes) sha256={digest[:16]}...")
    print(f"\nVerified all {len(manifest)} GSE155000 count files in {args.out_dir}")


if __name__ == "__main__":
    main()
