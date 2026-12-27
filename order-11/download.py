from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
for name,digest in [('graph11.is6.gz','18ec2512a184a8bba9442870a58ee10e7321e9f4bba25e0c3dc8bef13aae19d4')]:
    p=Path(name)
    if not p.exists():
        with urlopen('https://users.cecs.anu.edu.au/~bdm/data/'+name,timeout=180) as f,p.open('xb') as g:
            while b:=f.read(1048576):g.write(b)
    with p.open('rb') as f:
        h=sha256()
        while b:=f.read(1048576):h.update(b)
    assert h.hexdigest()==digest
    print(name,'matches original run')
