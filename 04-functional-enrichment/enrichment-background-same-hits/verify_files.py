"""Verify the supplied file inventory without changing data or contacting any service."""
from pathlib import Path
import hashlib
def verify():
    d=Path(__file__).resolve().parent
    seen=set()
    errors=[]
    for line in (d/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        digest,rel=line.split('  ',1)
        path=(d/rel).resolve()
        if not path.is_relative_to(d) or rel in seen: raise ValueError('Invalid manifest entry')
        seen.add(rel)
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            errors.append(rel)
    if errors: raise SystemExit('Digest or missing file: '+', '.join(errors))
    if not seen: raise SystemExit('Empty manifest')
    print(f'{len(seen)} listed files match their recorded SHA-256 values.')
if __name__=='__main__': verify()
