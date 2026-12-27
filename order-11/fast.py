from numba import njit,prange,set_num_threads
import numpy as np, gzip, math
from pathlib import Path
set_num_threads(6)
@njit(cache=True)
def evaluate(code,n,exclude=-1,other=-1):
    # int64 bound proved only for n<=11. At n=12 dense graphs overflow silently.
    if n>11:raise ValueError('evaluate: n<=11 required')
    a=np.zeros((n-1,n-1),np.int64)
    d=np.zeros(n,np.int64)
    b=0
    m=0
    for i in range(n):
        for j in range(i):
            if (((int(code[1+b//6])-63)>>(5-b%6))&1) and b!=exclude and b!=other:
                d[i]+=1
                d[j]+=1
                m+=1
                if i<n-1:a[i,j]=a[j,i]=-1
            b+=1
    r=n-1
    for i in range(r):a[i,i]=d[i]
    prev=1
    for k in range(r):
        pivot=a[k,k]
        if not pivot:return 0,0,m
        for i in range(r):
            if i==k:continue
            c=a[i,k]
            for j in range(r):
                if j!=k:
                    z=pivot*a[i,j]-c*a[k,j]
                    a[i,j]=z//prev
            a[i,k]=-c
        a[k,k]=prev
        prev=pivot
    num=0
    for i in range(r):
        num+=2*m*d[i]*a[i,i]
        for j in range(r):num-=d[i]*d[j]*a[i,j]
    den=prev*2*m
    g=math.gcd(num,den)
    return num//g,den//g,m

@njit(parallel=True,cache=True)
def batch(lines,n):
    if n>11:raise ValueError('batch: n<=11 required')
    out=np.empty((len(lines),3),np.int64)
    for i in prange(len(lines)):
        x,y,m=evaluate(lines[i],n)
        out[i,0]=x
        out[i,1]=y
        out[i,2]=m
    return out

def build():
    import time
    start=time.time()
    path=Path('buckets')
    path.mkdir(exist_ok=True)
    dtype=np.dtype([('x','i8'),('y','i8'),('s','S9')])
    count=0
    started=set()
    with gzip.open('graph10c.g6.gz') as f:
        while data:=f.read(2000000):
            a=np.frombuffer(data,np.uint8).reshape(-1,10)
            assert (a[:,0]==73).all() and (a[:,9]==10).all()
            vals=batch(a,10)
            assert (vals[:,1]>0).all()
            rows=np.empty(len(a),dtype=dtype)
            rows['x']=vals[:,0]
            rows['y']=vals[:,1]
            rows['s']=np.frombuffer(data,dtype='S10')
            order=np.argsort(vals[:,2],kind='stable')
            for m,ids in enumerate(np.split(order,np.bincount(vals[:,2],minlength=46).cumsum()[:-1])):
                if len(ids):
                    with open(path/f'{m}.bin','ab' if m in started else 'wb') as file:rows[ids].tofile(file)
                    started.add(m)
            count+=len(a)
            if count%2000000==0:print(count,time.time()-start,flush=True)
    print(count,time.time()-start,flush=True)
    assert count==11716571
if __name__=='__main__':build()
