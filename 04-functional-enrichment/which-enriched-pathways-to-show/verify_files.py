"""Verify packaged file digests without changing files."""
from hashlib import sha256
from pathlib import Path

here = Path(__file__).resolve().parent
lines = (here / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
seen = set()
for line in lines:
    if not line.strip():
        continue
    digest, name = line.split("  ", 1)
    f = (here / name).resolve()
    if not f.is_relative_to(here) or f in seen or sha256(f.read_bytes()).hexdigest() != digest:
        raise SystemExit("File check failed for " + name)
    seen.add(f)
print("Verified", len(seen), "files against SHA256SUMS.txt.")
