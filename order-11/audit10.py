from fast import batch,evaluate,np,njit,prange,gzip
from itertools import combinations
from collections import defaultdict,Counter
from time import perf_counter as clock
from pathlib import Path
import json
@njit(cache=True)
def flag(a,n):
    level=2
    for i in range(n):
        for j in range(i):
            direct=(a[i]>>j)&1
            z=a[i]&a[j]
            if not direct and not z:return 0
            if level==2:
                z=z&(z-1)
                if not z or (not direct and not(z&(z-1))):level=1
    return level
@njit(parallel=True,cache=True)
def flags(lines,n):
    out=np.empty(len(lines),np.uint8)
    for i in prange(len(lines)):
        a=np.zeros(n,np.int64);b=0
        for x in range(n):
            for y in range(x):
                if ((int(lines[i,1+b//6])-63)>>(5-b%6))&1:
                    a[x]|=1<<y;a[y]|=1<<x
                b+=1
        out[i]=flag(a,n)
    return out
def decks(c,n):
    indices=[b for b in range(n*(n-1)//2) if ((int(c[1+b//6])-63)>>(5-b%6))&1]
    return tuple(sorted(evaluate(c,n,e)[:2] for e in indices))
def double(c,n):
    indices=[b for b in range(n*(n-1)//2) if ((int(c[1+b//6])-63)>>(5-b%6))&1]
    return sorted(evaluate(c,n,e,f)[:2] for e,f in combinations(indices,2))
def analyze(lines,n,lvl):
    t=clock();vals=batch(lines,n);assert (vals[:,1]>0).all()
    t1=clock();ids=np.lexsort(vals.T)
    v=vals[ids];same=np.all(v[1:]==v[:-1],axis=1)
    tied=ids[np.r_[same,False]|np.r_[False,same]]
    t2=clock();groups=defaultdict(list)
    for i in tied:groups[tuple(vals[i]),decks(lines[i],n)].append(i)
    t3=clock();wins=[];pairs=0;count=0
    for g in groups.values():
        if len(g)<2:continue
        count+=1
        d={i:double(lines[i],n) for i in g}
        for i,j in combinations(g,2):
            pairs+=1
            if d[i]!=d[j]:wins.append([lines[z].tobytes().strip().decode() for z in [i,j]])
    print('level,graphs,tied K graphs,tied D1 groups,pairs,separations,times K sort D1 D2',lvl,len(lines),len(tied),count,pairs,len(wins),t1-t,t2-t1,t3-t2,clock()-t3,flush=True)
    return wins
if __name__=='__main__':
    data=np.frombuffer(gzip.open('graph10c.g6.gz').read(),np.uint8).reshape(-1,10).copy()
    assert len(data)==11716571
    flags(data[:10],10);batch(data[:10],10);decks(data[0],10);double(data[0],10)
    t=clock();f=flags(data,10)
    print('counts including K10',np.bincount(f),'seconds',clock()-t,flush=True)
    for i in [2,1]:
        assert not analyze(data[f>=i],10,i)
    wins=analyze(data,10,0)
    print(wins)
    assert {frozenset(x) for x in wins}=={frozenset(g['g6']) for g in json.loads(Path('separations10.json').read_text())}
    print('PASS')
