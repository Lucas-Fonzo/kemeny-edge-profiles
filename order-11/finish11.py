"""Complete the missing order-11 edge counts from the filtered cache."""
from bench11 import *
import numba, os, hashlib
from contextlib import ExitStack
from time import strftime
numba.set_num_threads(min(10,numba.config.NUMBA_NUM_THREADS))
folder=Path('finish11')
folder.mkdir(exist_ok=True)
tab=np.loadtxt('levels11.csv',delimiter=',',dtype=np.int64)
counts=tab[:,2:].sum(1)
target=[25,36,26,35,27,34,28,33,29,32,31]
def say(*s):print(strftime('%H:%M:%S'),*s,flush=True)
def part(m):return folder/f'edges{m}.bin'
def digest(path):
    sha=hashlib.sha256()
    with open(path,'rb') as f:
        while b:=f.read(1<<24):sha.update(b)
    return sha.hexdigest()
def code_digest():
    sha=hashlib.sha256()
    for name in ['fast.py','audit10.py','bench11.py','finish11.py']:
        sha.update(Path(__file__).with_name(name).read_bytes().replace(b'\r\n',b'\n'))
    return sha.hexdigest()
CODE=code_digest()
def seal(body):
    return hashlib.sha256(json.dumps(body,sort_keys=True).encode()).hexdigest()
def manifest():return json.loads((folder/'cache.json').read_text())
def split():
    """Partition every nonempty edge count and record the hash of each part."""
    every=[m for m in range(56) if counts[m]]
    if (folder/'cache.json').exists():
        old=manifest()
        if old.get('counts')!=tab[:,2:].tolist() or old.get('sha256')!=digest('full11.bin') or sorted(map(int,old.get('parts',{})))!=every:
            raise RuntimeError('finish11/cache.json does not match full11.bin. Use an empty finish11 folder.')
        say('split reused, hashes OK');return
    assert Path('full11.bin').stat().st_size==8*sum(counts)
    seen=np.zeros((56,2),np.int64)
    start=clock()
    sha=hashlib.sha256()
    with ExitStack() as ctx:
        fs={m:ctx.enter_context(part(m).open('wb')) for m in every}
        with open('full11.bin','rb') as f:
            while len(x:=np.fromfile(f,dtype=np.int64,count=2000000)):
                sha.update(x)
                edges=x>>56
                seen+=np.bincount(edges*2+((x>>55)&1),minlength=112).reshape(56,2)
                for m in np.unique(edges):x[edges==m].tofile(fs[int(m)])
    assert np.array_equal(seen,tab[:,2:])
    for m in every:assert part(m).stat().st_size==8*counts[m]
    info=dict(sha256=sha.hexdigest(),counts=seen.tolist(),parts={m:digest(part(m)) for m in every},elapsed=clock()-start)
    tmp=folder/'cache.new';tmp.write_text(json.dumps(info));tmp.replace(folder/'cache.json')
    say('split OK',clock()-start)
@njit(cache=True)
def coherent(xs,m):
    """Each record must carry m and have exactly m edges in its mask."""
    for x in xs:
        if x>>56!=m:return False
        z=x&((1<<55)-1);c=0
        while z:
            z&=z-1;c+=1
        if c!=m:return False
    return True
def load(m,source,n):
    """Return a checkpoint only if it is intact and was produced by this code from this input."""
    r=json.loads((folder/f'm{m}.json').read_text())
    if not isinstance(r,dict):raise RuntimeError(f'm{m}.json: invalid')
    body={k:v for k,v in r.items() if k!='seal'}
    if r.get('seal')!=seal(body) or r.get('code')!=CODE or r.get('input')!=source or r.get('m')!=m or r.get('n')!=n:
        raise RuntimeError(f'm{m}.json does not match the current code and input. Remove it to recompute.')
    return r
@njit(parallel=True,cache=True)
def packed(xs):
    # 38-bit fingerprint, 26-bit index. Extra collisions only add work.
    out=np.empty(len(xs),np.int64)
    for i in prange(len(xs)):
        h,d,m=evaluate(code11(xs[i]),11)
        z=(h*1000000000039)^(d*917699)^m
        z=(z^(z>>21))*2862933555777941757
        out[i]=(z&(-1<<26))|i
    return out
@njit(cache=True)
def candidates(a):
    ids=[]
    for i in range(len(a)):
        h=a[i]>>26
        if (i>0 and a[i-1]>>26==h) or (i+1<len(a) and a[i+1]>>26==h):
            ids.append(a[i]&67108863)
    return np.asarray(ids,dtype=np.int64)
@njit(parallel=True,cache=True)
def profiles(xs,m):
    a=np.empty((len(xs),m,2),np.int64)
    for i in prange(len(xs)):
        c=code11(xs[i]);j=0
        for k in range(55):
            if (xs[i]>>k)&1:
                x,y,_=evaluate(c,11,k)
                a[i,j,0]=x;a[i,j,1]=y
                j+=1
    return a
def solve(m):
    dest=folder/f'm{m}.json'
    source=digest(part(m))
    if source!=manifest()['parts'].get(str(m)):raise RuntimeError(f'edges{m}.bin does not match cache.json')
    if dest.exists():
        load(m,source,int(counts[m]));say('checkpoint verified',m);return
    t=clock()
    xs=np.fromfile(part(m),dtype=np.int64)
    if len(xs)!=counts[m] or len(xs)>=2**26 or not coherent(xs,m):raise RuntimeError(f'edges{m}.bin: inconsistent records')
    say('start',m,len(xs))
    a=packed(xs);p=clock()
    a.sort()
    ys=xs[candidates(a)]
    del a,xs
    q=clock()
    say('K screened',m,len(ys),q-t)
    base=defaultdict(list)
    for x in ys:
        key=evaluate(code11(x),11)
        assert key[1]>0 and key[2]==m
        base[key].append(x)
    data=[(k,x) for k,g in base.items() if len(g)>1 for x in g]
    del base
    heads=defaultdict(list)
    for j in range(0,len(data),10000):
        chunk=data[j:j+10000]
        vals=profiles(np.array([x for k,x in chunk],np.int64),m)
        for (k,x),v in zip(chunk,vals):
            heads[k,v[np.lexsort(v.T)].tobytes()].append(x)
    ties=[];pairs=0;wins=0
    for g in heads.values():
        if len(g)<2:continue
        codes=[code11(x) for x in g]
        assert len({decks(c,11) for c in codes})==1
        decks2=[double(c,11) for c in codes]
        ties.append([c.tobytes().decode('ascii') for c in codes])
        for i,j in combinations(range(len(codes)),2):
            pairs+=1
            if decks2[i]!=decks2[j]:wins+=1
    result=dict(m=m,n=int(counts[m]),screen=len(ys),exact=len(data),ties=ties,pairs=pairs,wins=wins,K=p-t,sort=q-p,rest=clock()-q,code=CODE,input=source)
    result['seal']=seal(result)
    tmp=dest.with_suffix('.new')
    tmp.write_text(json.dumps(result));tmp.replace(dest)
    say({k:v for k,v in result.items() if k not in ('code','input','seal')})
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    say('threads',numba.get_num_threads())
    split()
    for m in target:solve(m)
    say('DONE')
