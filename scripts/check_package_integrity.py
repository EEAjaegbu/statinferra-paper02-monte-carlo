"""Check packaged SHA-256 payloads; the inventory excludes itself."""
from pathlib import Path
import csv,hashlib
root=Path(__file__).resolve().parents[1]
with (root/'FILE_INVENTORY.csv').open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
for r in rows:
    p=root/r['Path']; assert p.is_file(),r['Path']; assert p.stat().st_size==int(r['Bytes']),r['Path']; assert hashlib.sha256(p.read_bytes()).hexdigest()==r['SHA256'],r['Path']
print(f'PASS: all {len(rows)} listed files match size and SHA-256.')
