# streams the GTDB archive of representative genomes (one per species cluster) in ordered ranges, counts STRs per genome
import sys,os,io,re,time,threading,queue,tarfile,urllib.request,numpy as np,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import agglib as al
from isal import igzip,isal_zlib
URL,OUT=sys.argv[1],sys.argv[2]; NC=int(sys.argv[3]); CH=32<<20; os.makedirs(OUT,exist_ok=True)
SZ=int(urllib.request.urlopen(urllib.request.Request(URL,method='HEAD'),timeout=60).headers['Content-Length']); t0=time.time(); nch=(SZ+CH-1)//CH
def rng(i):
    a=i*CH; b=min(SZ,a+CH)-1
    for k in range(9):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}'}),timeout=60) as r: d=r.read()
            assert r.status==206 and len(d)==b-a+1; return d
        except Exception as e: time.sleep(min(60,3*2**k)); er=e
    raise er
class S(io.RawIOBase):
    def __init__(s): s.ex=cf.ThreadPoolExecutor(NC); s.f=[s.ex.submit(rng,i) for i in range(min(NC*2,nch))]; s.i=len(s.f); s.d=isal_zlib.decompressobj(31); s.buf=b''; s.p=0; s.got=0
    def readable(s): return True
    def read(s,n=-1):
        while len(s.buf)-s.p<n and s.f:
            z=s.f.pop(0).result(); s.got+=len(z)
            if s.i<nch: s.f.append(s.ex.submit(rng,s.i)); s.i+=1
            s.buf=s.buf[s.p:]+s.d.decompress(z); s.p=0
        r=s.buf[s.p:s.p+n]; s.p+=len(r); return r
src=S(); tf=tarfile.open(fileobj=src,mode='r|',bufsize=1<<20); F=[f for f in al.AD.names if f not in('name0','nameln')]; RR=[];NM=[];HH=[];part=0; nb=0
def one(nm,z):
    fa=igzip.decompress(z) if z[:2]==b'\x1f\x8b' else z; R,_,H,_=al.scan(fa,0); return nm,R,H,len(fa)
def flush():
    global part,RR,NM,HH
    if not RR: return
    R=np.concatenate(RR); H=[]
    for i,h in enumerate(HH): h['rec']=i; H.append(h)
    np.savez(f'{OUT}/part{part:04d}.tmp.npz',names=np.array(NM),hits=np.concatenate(H),**{f:R[f] for f in F}); os.replace(f'{OUT}/part{part:04d}.tmp.npz',f'{OUT}/part{part:04d}.npz'); part+=1; RR=[];NM=[];HH=[]
ex=cf.ThreadPoolExecutor(2); pend=[]; n=0
def take(f):
    global nb,n
    a,R,H,b=f.result()
    if len(R): NM.append(a); RR.append(R); HH.append(H)
    nb+=b; n+=1
    if n%2000==0: d=time.time()-t0; print(n,f'{nb/1e9:.0f} Gb {src.got/1e6/d:.0f} MB/s eta {d/src.got*(SZ-src.got)/60:.0f} min',flush=True)
    if len(RR)>=5000: flush()
for m in tf:
    if not m.isfile() or not re.search(r'\.f(n|as?t?)a(\.gz)?$',m.name): continue
    pend.append(ex.submit(one,re.sub(r'_genomic.*','',os.path.basename(m.name)),tf.extractfile(m).read()))
    while len(pend)>40: take(pend.pop(0))
for f in pend: take(f)
flush(); print('DONE',n,nb,round(time.time()-t0),flush=True)
