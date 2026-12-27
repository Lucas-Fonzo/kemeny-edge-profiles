from audit10 import *
@njit(cache=True)
def code11(x):
    row=np.zeros(11,np.uint8)
    row[0]=74
    for j in range(10):
        v=0
        for i in range(6):
            v=(v<<1)|(x&1)
            x>>=1
        row[j+1]=63+v
    row[10]=63+((int(row[10])-63)&32)
    return row
@njit(parallel=True,cache=True)
def keys(xs):
    out=np.empty(len(xs),np.int64)
    for i in prange(len(xs)):
        x,y,m=evaluate(code11(xs[i]),11)
        out[i]=(x*1000000000039)^(y*917699)^m
    return out
def bench(xs):
    keys(xs[:3]);row=code11(xs[0]);decks(row,11);double(row,11)
    t=clock();h=keys(xs);a=clock()
    order=np.argsort(h);h=h[order]
    eq=h[1:]==h[:-1]
    ids=order[np.r_[False,eq]|np.r_[eq,False]];b=clock()
    groups=defaultdict(list)
    for i in ids:
        c=code11(xs[i])
        groups[(evaluate(c,11),decks(c,11))].append(c)
    d=clock();tied=pair=win=0
    for g in groups.values():
        if len(g)<2:continue
        tied+=len(g)
        vals=[double(c,11) for c in g]
        for u,v in combinations(vals,2):
            pair+=1;win+=int(u!=v)
    print('n, K candidates, D1 tied graphs, pairs, wins, times K/sort/D1/D2',len(xs),len(ids),tied,pair,win,*[round(z,4) for z in (a-t,b-a,d-b,clock()-d)],flush=True)
def extract(path,edge=0):
    parts=[];t=clock()
    with open(path,'rb') as f:
        while len(x:=np.fromfile(f,dtype=np.int64,count=2000000)):
            parts.append(x[(x>>56)==edge] if edge else x[(x&(1<<55))>0])
    xs=np.concatenate(parts)
    print('edge or 0=robust',edge,len(xs),'read',clock()-t,flush=True)
    return xs
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        bench(extract('full11.bin',int(arg)))

