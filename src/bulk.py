# streams RefSeq release volumes, scans every finished replicon, saves per-replicon counts and tract loci
import sys,os,re,time,json,urllib.request,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import scanlib as sl
from isal import isal_zlib
OUT=sys.argv[1]; me=int(sys.argv[2]); nw=int(sys.argv[3]); os.makedirs(OUT,exist_ok=True)
vols=json.load(open(OUT+'/volumes.json'))[me::nw]
WGS=re.compile(rb'^(NZ_)?[A-Z]{4,6}\d{8,}')
def records(url):
    for k in range(6):
        try:
            with urllib.request.urlopen(url,timeout=90) as r: z=r.read()
            break
        except Exception as e:
            if k==5: raise
            time.sleep(5*(k+1))
    d=isal_zlib.decompressobj(31); buf=[]; tail=b''; mv=memoryview(z)
    for i in range(0,len(z),1<<20):
        c=d.decompress(mv[i:i+(1<<20)])
        while d.eof and d.unused_data: u=d.unused_data; d=isal_zlib.decompressobj(31); c+=d.decompress(u)
        c=tail+c; j=c.rfind(b'\n>'); 
        if j<0: tail=c; 
        else:
            parts=c[:j+1]; tail=c[j+1:]
            yield parts
    yield tail
for name,url in vols:
    f=f'{OUT}/{name}.npz'
    if os.path.exists(f): continue
    t0=time.time(); RR=[];HH=[];HT=[];nb=0;nrec=0; carry=0
    try:
        for part in records(url):
            keep=[]; 
            for q in re.split(rb'\n(?=>)',part):
                if not q.startswith(b'>'): continue
                h=q[1:q.find(b'\n')]; nrec+=1
                if WGS.match(h) or b'whole genome shotgun' in h: continue
                keep.append(q)
            if not keep: continue
            fa=b'\n'.join(keep)+b'\n'; nb+=len(fa); R,h,H=sl.scan(fa,maxh=max(20000,len(fa)//400)); H['rec']+=carry; carry+=len(R); RR.append(R); HH+=h; HT.append(H)
        if RR:
            R=np.concatenate(RR); H=np.concatenate(HT)
            np.savez(f+'.tmp.npz',**{c:(R[c].astype(np.int32) if c not in() else R[c]) for c in R.dtype.names},hdr=np.array(HH),**{'h_'+c:H[c] for c in H.dtype.names})
            os.replace(f+'.tmp.npz',f)
        else: np.savez(f,empty=np.zeros(1))
        print(name,'seen',nrec,'kept',carry,'Mb',nb//10**6,'loci',sum(map(len,HT)),round(time.time()-t0,1),flush=True)
    except Exception as e: print(name,'ERR',repr(e)[:200],flush=True)
print('DONE',flush=True)
