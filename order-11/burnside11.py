"""Independent histogram of simple unlabeled graphs by edge count (Burnside)."""
from collections import Counter
from itertools import combinations
from math import factorial,prod
from pathlib import Path
import numpy as np
def parts(n,b=1):
    if not n:yield []
    for k in range(b,n+1):
        for p in parts(n-k,k):yield [k]+p
def histogram(n):
    size=n*(n-1)//2+1
    sums=[0]*size
    for partition in parts(n):
        w=factorial(n)//prod(i**a*factorial(a) for i,a in Counter(partition).items())
        perm=[]
        for l in partition:
            i=len(perm);perm+=list(range(i+1,i+l))+[i]
        pairs=set(combinations(range(n),2))
        poly=[1]
        while pairs:
            z=next(iter(pairs));length=0
            while z in pairs:
                pairs.remove(z)
                length+=1
                z=tuple(sorted(perm[i] for i in z))
            poly=[a+b for a,b in zip(poly+[0]*length,[0]*length+poly)]
        sums=[x+w*y for x,y in zip(sums,poly)]
    assert all(z%factorial(n)==0 for z in sums)
    return [z//factorial(n) for z in sums]
if __name__=='__main__':
    h=histogram(11)
    actual=np.loadtxt('levels11.csv',delimiter=',',dtype=np.int64)[:,1:].sum(1)
    assert h==actual.tolist()
    print('Burnside OK',len(h),'bins',sum(h),'graphs')
