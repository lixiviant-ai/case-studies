"""Download official Kang et al. (2018) GSE96583 Batch 2 files from NCBI GEO and verify SHA-256 digests."""
from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo"
FILES = {
    "GSE96583_batch2.genes.tsv.gz": {
        "url": f"{BASE_URL}/series/GSE96nnn/GSE96583/suppl/GSE96583_batch2.genes.tsv.gz",
        "sha256": "1736b1ef99a6a4d6833c7c8e62e1e08a725128a1d7c47d972e45f503aa3d5c0b",
    },
    "GSE96583_batch2.total.tsne.df.tsv.gz": {
        "url": f"{BASE_URL}/series/GSE96nnn/GSE96583/suppl/GSE96583_batch2.total.tsne.df.tsv.gz",
        "sha256": "c29bbef5262e1869b4e5a23e7b6a1cb7a2998e54ab008b1cf3b628c1df51e439",
    },
    "GSM2560248_2.1.mtx.gz": {
        "url": f"{BASE_URL}/samples/GSM2560nnn/GSM2560248/suppl/GSM2560248_2.1.mtx.gz",
        "sha256": "9c0c806a5f00d07625bd4c97aa0be6305a0b33e9305db4bf14568e82ad933603",
    },
    "GSM2560248_barcodes.tsv.gz": {
        "url": f"{BASE_URL}/samples/GSM2560nnn/GSM2560248/suppl/GSM2560248_barcodes.tsv.gz",
        "sha256": "a49711bc4f854d77aa9914e6b4cf27d9c6e2f90e38834b801be8b3d12082975a",
    },
    "GSM2560249_2.2.mtx.gz": {
        "url": f"{BASE_URL}/samples/GSM2560nnn/GSM2560249/suppl/GSM2560249_2.2.mtx.gz",
        "sha256": "171d53b27e9727cf88318c2e0f54607855606e98952e81b8e858380e8f5c7995",
    },
    "GSM2560249_barcodes.tsv.gz": {
        "url": f"{BASE_URL}/samples/GSM2560nnn/GSM2560249/suppl/GSM2560249_barcodes.tsv.gz",
        "sha256": "962779964da16a5e035e1365f43c3568a9b7183c59570419866758068443d321",
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch GSE96583 Batch 2 raw files from NCBI GEO.")
    parser.add_argument("--out-dir", type=Path, default=Path("raw"), help="Destination directory for GEO downloads.")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    manifest = {}
    for filename, info in FILES.items():
        dst = args.out_dir / filename
        if not dst.exists():
            print(f"Downloading {filename} ...", flush=True)
            urllib.request.urlretrieve(info["url"], dst)
        digest = sha256_file(dst)
        if digest != info["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {filename}: got {digest}, expected {info['sha256']}")
        manifest[filename] = {"bytes": dst.stat().st_size, "sha256": digest, "url": info["url"]}
        print(f"OK {filename:40s} {dst.stat().st_size:>10,d} B  sha256={digest[:16]}...", flush=True)

    (args.out_dir / "gse96583_sha256.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"All {len(FILES)} GSE96583 Batch 2 files verified in {args.out_dir}.")


if __name__ == "__main__":
    main()
