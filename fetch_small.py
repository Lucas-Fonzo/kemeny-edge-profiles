from minimal import hashes,Path,hashlib
from urllib.request import urlopen
for n,digest in hashes.items():
    name=f'graph{n}c.g6'
    p=Path(name)
    data=p.read_bytes() if p.exists() else urlopen('https://users.cecs.anu.edu.au/~bdm/data/'+name,timeout=60).read()
    if hashlib.sha256(data).hexdigest()!=digest:raise ValueError(name)
    if not p.exists():p.write_bytes(data)
