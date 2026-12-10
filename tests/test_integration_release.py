from pathlib import Path
import csv,ast,hashlib
r=Path(__file__).resolve().parents[1];a=list(csv.DictReader((r/'manifests/integration_script_provenance.tsv').open(),delimiter='\t'))
assert len(a)>=60 and len({i['release_file'] for i in a})==len(a)
for i in a:
 p=r/i['release_file'];s=p.read_text('utf8');assert hashlib.sha256(s.encode()).hexdigest()==i['release_sha256'],p
 if p.suffix=='.py':ast.parse(s)
for p in (r/'integration_assets').rglob('*.py'):ast.parse(p.read_text('utf8'))
print('PASS release manifest, syntax, normalized SHA:',len(a))
