"""Verify frozen companion file bytes. No downloads or writes."""
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
items=(root/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
for line in items:
    digest,name=line.split("  ",1)
    f=(root/name).resolve()
    if not f.is_relative_to(root) or not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=digest:
        raise SystemExit(f"Changed or missing file: {name}")
print("PASS.",len(items),"companion files match the frozen manifest.")
