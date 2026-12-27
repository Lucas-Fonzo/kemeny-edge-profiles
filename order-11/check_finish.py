from finish11 import *
import networkx as nx
import sys

from stress import K,Q
def mask(edges):
    return sum(1<<(max(i,j)*(max(i,j)-1)//2+min(i,j)) for i,j in edges)|(len(edges)<<56)
def check(x):
    c=code11(x);g=nx.from_graph6_bytes(c.tobytes())
    edges=list(g.edges)
    assert (mask(edges)&((1<<55)-1))==(int(x)&((1<<55)-1))
    assert len(edges)==x>>56
    assert nx.diameter(g)==2
    a,b,m=evaluate(c,11)
    assert Q(a,b)==K(11,edges)
    p=profiles(np.array([x],np.int64),m)[0]
    assert tuple(sorted(map(tuple,p)))==decks(c,11)
    for e in (edges[0],edges[-1]):
        i,j=sorted(e)
        a,b,_=evaluate(c,11,j*(j-1)//2+i)
        assert (Q(a,b) if b else None)==K(11,[f for f in edges if f!=e])
def positive():
    A='04 06 09 15 17 26 28 37 48 49 58 59 '.split()
    xy=[mask([tuple(map(int,e)) for e in A+add]+[(8,10),(9,10)]) for add in [['19','38'],['18','39']]]
    xs=np.array(xy,np.int64)
    assert sorted(candidates(np.sort(packed(xs))))==[0,1]
    p=profiles(xs,16)
    assert sorted(map(tuple,p[0]))==sorted(map(tuple,p[1]))
    c,d=map(code11,xs)
    assert evaluate(c,11)==evaluate(d,11) and decks(c,11)==decks(d,11)
    assert double(c,11)!=double(d,11)
    print('Positive control: Whitney pair at n=11 outside diameter constraint detected')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    numba.set_num_threads(2)
    positive()
    rnd=np.random.default_rng(20261227)
    for m in target:
        xs=np.memmap(part(m),mode='r',dtype=np.int64)
        assert len(xs)==counts[m]
        sample=xs[rnd.choice(len(xs),1500,replace=False)]
        for x in sample[:10]:check(x)
        both=np.concatenate((sample,sample[::-1]))
        assert np.array_equal(np.sort(candidates(np.sort(packed(both)))),np.arange(len(both)))
    print('110 graphs, 330 spectral checks, 16500 duplicate pairs OK',flush=True)
    from control11 import control
    numba.set_num_threads(min(10,numba.config.NUMBA_NUM_THREADS))
    control()
