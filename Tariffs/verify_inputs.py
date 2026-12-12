"""Check the bytes of separately obtained competition workbooks."""
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parent
for line in (root / 'input-sha256.tsv').read_text().splitlines():
    name, digest = line.split('\t')
    path = root / 'inputs' / name
    if not path.is_file():
        raise SystemExit(f'Missing {name}; obtain the archive from the organizer.')
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit(f'{name}: SHA-256 mismatch.')
    print(f'{name}: OK')
