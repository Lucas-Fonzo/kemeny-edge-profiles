"""The pipeline must refuse forged checkpoints, altered data and orders above 11. Uses a temporary folder."""
import finish11 as F
from finish11 import np,json,Path,evaluate,batch
import tempfile
def refuses(f,err,text):
    try:f()
    except err as e:
        if text not in str(e):raise
        return
    raise SystemExit('ACCEPTED: '+text)
star=sum(1<<(i*(i-1)//2) for i in range(1,11))|(10<<56)
with tempfile.TemporaryDirectory() as tmp:
    F.folder=Path(tmp);F.counts=np.bincount([10],minlength=56);dest=F.folder/'m10.json'
    def put(x):
        np.array([x],np.int64).tofile(F.part(10))
        (F.folder/'cache.json').write_text(json.dumps(dict(parts={10:F.digest(F.part(10))})))
    put(star);F.solve(10);good=dest.read_text();F.solve(10)
    for bad in ['{"m":10,"ties":[]}',good.replace('"wins": 0','"wins": 1')]:
        if bad==good:raise SystemExit('test did not alter the checkpoint')
        dest.write_text(bad);refuses(lambda:F.solve(10),RuntimeError,'does not match the current code')
    dest.write_text(good);np.array([star^1],np.int64).tofile(F.part(10))
    refuses(lambda:F.solve(10),RuntimeError,'does not match cache.json')
    for x in [star^1,star^(1<<56)]:
        put(x);dest.unlink(missing_ok=True);refuses(lambda:F.solve(10),RuntimeError,'inconsistent records')
row=np.full(12,126,np.uint8);row[0]=75
refuses(lambda:evaluate(row,12),ValueError,'n<=11')
refuses(lambda:batch(row[None],12),ValueError,'n<=11')
print('Guards OK: forged or edited checkpoint, altered part, inconsistent mask, n=12')
