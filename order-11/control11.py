"""End-to-end positive control: run the real solve() where separating pairs are known to exist.

Input: all connected graphs of order 11 with 14 to 18 edges, no diameter restriction, read from the
catalogue. control11.json holds the counts and the 35 pairs obtained by the independent search.
"""
import finish11 as F
from finish11 import np,njit,json,Path,combinations,evaluate,code11,double
import gzip,tempfile
@njit(cache=True)
def pick(d,x,out):
    """Decode incremental sparse6 and keep connected graphs with 14 to 18 edges."""
    p=k=0
    while p<len(d):
        if d[p]==58:
            assert d[p+1]==74
            x=0;p+=2
        else:
            assert d[p]==59
            p+=1
        v=0;w=0;b=0
        while d[p]!=10:
            w=((w<<6)|(int(d[p])-63))&2047;b+=6;p+=1
            while b>=5:
                b-=5;u=(w>>b)&15
                if v>=11:continue
                v+=(w>>(b+4))&1
                if u>v:v=u
                elif v<11:x^=1<<(v*(v-1)//2+u)
        p+=1
        z=x;c=0
        while z:
            z&=z-1;c+=1
        if 14<=c<=18 and evaluate(code11(x),11)[1]>0:
            out[k]=x|(c<<56);k+=1
    return x,k
def control():
    want=json.loads(Path(__file__).with_name('control11.json').read_text())
    x=0;parts=[]
    with gzip.open('graph11.is6.gz') as f:
        while b:=f.read(16000000):
            if not b.endswith(b'\n'):b+=f.readline()
            out=np.empty(b.count(b'\n'),np.int64)
            x,k=pick(np.frombuffer(b,np.uint8),x,out);parts.append(out[:k].copy())
    xs=np.concatenate(parts);old=F.folder,F.counts;found=set()
    try:
        with tempfile.TemporaryDirectory() as tmp:
            F.folder=Path(tmp);F.counts=np.bincount(xs>>56,minlength=56)
            for m in range(14,19):xs[xs>>56==m].tofile(F.part(m))
            (F.folder/'cache.json').write_text(json.dumps(dict(parts={m:F.digest(F.part(m)) for m in range(14,19)})))
            for m in range(14,19):
                F.solve(m);r=json.loads((F.folder/f'm{m}.json').read_text())
                assert [r['n'],r['exact'],len(r['ties']),r['pairs'],r['wins']]==want['counts'][str(m)],m
                for g in r['ties']:
                    d=[double(np.frombuffer(c.encode(),np.uint8),11) for c in g]
                    found|={frozenset((g[i],g[j])) for i,j in combinations(range(len(g)),2) if d[i]!=d[j]}
    finally:F.folder,F.counts=old
    assert found=={frozenset(p) for p in want['pairs']} and len(found)==35
    print('End-to-end control: solve() found all 35 known separating pairs (n=11, m=14..18, no diameter filter)')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    control()
