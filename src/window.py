# streams one genome per species and keeps dinucleotide counts per 5 kb window of every replicon of at least 200 kb
import sys,os,time,json,threading,urllib.request,concurrent.futures as cf,numpy as np
from isal import igzip
OUT=sys.argv[1]; L=json.load(open(OUT+'/list.json')); RATE=float(sys.argv[2]); W=5000
L=[(a,u) for a,u in L if not os.path.exists(f'{OUT}/{a}.npz')]; t0=time.time(); lock=threading.Lock(); nxt=[t0]; st=[0,0]
LUT=np.full(256,4,np.uint8)
for i,(a,b) in enumerate(zip(b'ACGT',b'acgt')): LUT[a]=i; LUT[b]=i
def work(b):
    r={}
    for q in b.split(b'>')[1:]:
        j=q.find(b'\n'); s=LUT[np.frombuffer(q[j+1:].replace(b'\n',b''),np.uint8)]; n=len(s)
        if n<200000: continue
        w=np.arange(n-1)//W; c=s[:-1].astype(np.int64)*5+s[1:]; k=(n-2)//W+1
        r[q[:j].split()[0].decode()]=np.bincount(w*25+c,minlength=k*25).reshape(k,25).astype(np.int16)
        r['len_'+q[:j].split()[0].decode()]=n
    return r
def go(x):
    a,u=x
    for k in range(8):
        with lock: nxt[0]=max(nxt[0]+1/RATE,time.time()); w=nxt[0]-time.time()
        if w>0: time.sleep(w)
        try:
            with urllib.request.urlopen(u,timeout=60) as r: b=r.read()
            np.savez_compressed(f'{OUT}/{a}.tmp.npz',**work(igzip.decompress(b))); os.replace(f'{OUT}/{a}.tmp.npz',f'{OUT}/{a}.npz'); break
        except Exception as e:
            if getattr(e,'code',0)==404: print(a,404,flush=True); break
            if getattr(e,'code',0)==429:
                with lock: nxt[0]=max(nxt[0],time.time())+20
            time.sleep(2*(k+1))
    else: st[1]+=1; return
    st[0]+=1
    if st[0]%500==0: print(st,len(L),round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(4) as ex: list(ex.map(go,L))
print('DONE',st,flush=True)
