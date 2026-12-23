"""One-sided minimality screen. All K equalities must survive mod p.
Resolve every residual candidate with exact spectra. Requires numpy, NetworkX, SymPy.
Place graph8c.g6 and graph9c.g6 in the same directory or two levels above.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
import hashlib
import numpy as np
import networkx as nx
from stress import K, sp
P=10_000_019
assert sp.isprime(P) and P>9**7 and 10*P**2<2**63
inv=np.array([0]+[pow(i,-1,P) for i in range(1,10)],dtype=np.int64)
def signatures(a):
    n=a.shape[1]
    assert 2<=n<=9
    deg=a.sum(2)
    # Pwalk-I. If an isolated vertex is present use a separate marker.
    L=a*inv[deg][:,:,None]-np.eye(n,dtype=np.int64)
    L%=P
    power=L
    tr=[None]
    coeff=[np.ones(len(a),dtype=np.int64)]
    for r in range(1,n):
        tr.append(power.trace(axis1=1,axis2=2)%P)
        coeff.append((-sum(coeff[r-i]*tr[i] for i in range(1,r+1))%P)*inv[r]%P)
        if r<n-1:power=power@L%P
    good=(deg.min(1)>0)&(coeff[-1]!=0)
    return [int(x)*pow(int(y),-1,P)%P if ok else -1 for x,y,ok in zip(coeff[-2],coeff[-1],good)]

hashes={8:'0002354f1ab3344a2706626a037ad15367bf23a2163aa68f552c3a169ca9a036',9:'ad4fda3b6c7157e6711270cdc9cefdc06ac5154d7bd6ce295e1ac41808755c65'}
def inputs(n):
    if n<=7:
        return [nx.to_numpy_array(g,dtype=np.int64) for g in nx.graph_atlas_g() if len(g)==n and nx.is_connected(g)]
    path=Path(f'graph{n}c.g6')
    if not path.exists():path=Path('../..')/path
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==hashes[n]
    # Parse graph6 via NetworkX rather than the earlier bit packing.
    return raw.splitlines()

def adj(a):
    return nx.to_numpy_array(nx.from_graph6_bytes(a),dtype=np.int64) if isinstance(a,bytes) else a

def exact(a):
    n=len(a)
    ed=list(zip(*np.triu(a,1).nonzero()))
    def deck(r):
        return Counter(K(n,[e for e in ed if e not in cut]) for cut in combinations(ed,r))
    return deck(0),deck(1),deck(2)

def run(n):
    raw=inputs(n)
    assert len(raw)==[0,0,1,2,6,21,112,853,11117,261080][n]
    groups=defaultdict(list)
    for start in range(0,len(raw),4096):
        arr=np.stack([adj(x) for x in raw[start:start+4096]])
        for i,(deg,k) in enumerate(zip(arr.sum((1,2)),signatures(arr))):
            assert k!=-1
            groups[deg,k].append(start+i)
    first=defaultdict(list)
    candidates=[(key,i) for key,ids in groups.items() if len(ids)>1 for i in ids]
    for start in range(0,len(candidates),256):
        batch=candidates[start:start+256]
        copies=[]
        for (deg,_),i in batch:
            a=adj(raw[i])
            u,v=np.triu(a,1).nonzero()
            b=np.repeat(a[None,:,:],len(u),axis=0)
            b[np.arange(len(u)),u,v]=b[np.arange(len(u)),v,u]=0
            copies.append(b)
        vals=signatures(np.concatenate(copies))
        offset=0
        for key,i in batch:
            m=int(key[0]//2)
            first[key,tuple(sorted(vals[offset:offset+m]))].append(i)
            offset+=m
    ties=checked=0
    for ids in first.values():
        if len(ids)<2:continue
        ties+=1
        decks=[exact(adj(raw[i])) for i in ids]
        for d,e in combinations(decks,2):
            if d[:2]==e[:2]:
                checked+=1
                assert d[2]==e[2],ids
    print('n, classes, screened in, tied keys, exact pairs, separations:',n,len(raw),len(candidates),ties,checked,0,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    for n in range(2,10):run(n)
