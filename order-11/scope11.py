from audit10 import *
import time
@njit(cache=True)
def decode(data,a,mask,m,counts,out):
    pos=0;k=0
    while pos<len(data):
        if data[pos]==58:
            assert data[pos+1]==74
            a[:]=0;mask=0;m=0;pos+=2
        else:
            assert data[pos]==59
            pos+=1
        v=0;buf=0;bits=0
        while data[pos]!=10:
            buf=(buf<<6)|(int(data[pos])-63);pos+=1;bits+=6
            while bits>=5:
                bits-=5;x=(buf>>bits)&15;v+=(buf>>(bits+4))&1
                if x>=11 or v>=11:continue
                if x>v:v=x;continue
                assert v!=x
                bit=1<<(v*(v-1)//2+x)
                m+=1 if (mask&bit)==0 else -1
                mask^=bit
                a[x]^=1<<v;a[v]^=1<<x
        pos+=1
        f=flag(a,11) if m<55 else 0
        counts[m,f]+=1
        if f:
            out[k]=mask|((f-1)<<55)|(m<<56);k+=1
    return mask,m,k
def scan():
    a=np.zeros(11,np.int64);out=np.empty(6000000,np.int64);counts=np.zeros((56,3),np.int64)
    import io
    class Source(io.FileIO):
        wait=0.
        def read(self,n=-1):
            while self.tell()+n>Path(self.name).stat().st_size and Path(self.name).stat().st_size<373004421:
                start=clock();time.sleep(.5);self.wait+=clock()-start
                if self.wait>800:raise TimeoutError()
            return super().read(n)
    src=Source('graph11.is6.gz','rb')
    raw=gzip.GzipFile(fileobj=src)
    decode(np.frombuffer(b':J\n',np.uint8),a,0,0,counts,out);counts[:]=0
    t=clock();cpu=0;mask=m=0;target=100000000
    with open('full11.bin','wb') as dst:
        while block:=raw.read(16000000):
            if not block.endswith(b'\n'):block+=raw.readline()
            data=np.frombuffer(block,np.uint8)
            # Numba does not check bounds: one output slot per record must exist.
            if block.count(b'\n')>len(out):raise RuntimeError('output buffer too small')
            start=clock()
            mask,m,k=decode(data,a,mask,m,counts,out)
            cpu+=clock()-start
            out[:k].tofile(dst)
            if counts.sum()>=target:
                print(counts.sum(),counts.sum(0),clock()-t,cpu,flush=True)
                target+=100000000
    print('total',counts.sum(0),'time',clock()-t,'decode/filter',cpu,'download stall',src.wait,flush=True)
    assert counts.sum()==1018997864 and np.array_equal(counts.sum(1),counts.sum(1)[::-1])
    assert counts[0,0]==counts[55,0]==1
    np.savetxt('levels11.csv',np.column_stack((np.arange(56),counts)),fmt='%d',delimiter=',',header='edges,excluded,ordinary_only,robust')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    scan()
