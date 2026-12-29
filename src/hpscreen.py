
import os,sys,gzip,pickle,glob,time,ctypes,collections,numpy as np
from multiprocessing import Pool
N=sys.argv[1]; O=N+'/scr/hp'; os.makedirs(O,exist_ok=True)
sys.path.insert(0,N+'/src'); import hypscreen
lib=ctypes.CDLL(N+'/src/hpscreen.so'); V=ctypes.c_void_p
def one(x):
    f,g=x; a=os.path.basename(f)[:-7]; o=f'{O}/{a}.pkl'
    if os.path.exists(o) or not os.path.exists(g): return 0
    S={}
    for r in gzip.open(f,'rt').read().split('>')[1:]: h,q=r.split('\n',1); S[h.split()[0]]=q.replace('\n','').upper()
    by=collections.defaultdict(list)
    for c in pickle.load(open(g,'rb'))[1]: by[c[0]].append(c)
    out=[]
    for sid,L in by.items():
        s=S.get(sid)
        if s is None: continue
        L.sort(key=lambda c:c[1]); st=np.array([c[1]-1 for c in L],np.int64); en=np.array([c[2] for c in L],np.int64); r=np.zeros(len(L),np.int16); lib.scan(ctypes.c_char_p(s.encode()),st.ctypes.data_as(V),en.ctypes.data_as(V),len(L),150,r.ctypes.data_as(V),ctypes.c_long(len(s)))
        sd=np.array([c[3]=='+' for c in L]); near=np.zeros(len(L),bool)
        for p,q,k in hypscreen.arrays(s):
            j=int(np.searchsorted(st,p,'right')-1)
            if any(0<=t<len(L) and st[t]<=p and en[t]>=q for t in (j,j-1)): continue
            for t,d in ((j,p-en[j] if j>=0 else 1e9),(j+1,st[j+1]-q if j+1<len(L) else 1e9)):
                if 0<=t<len(L) and d<=300: near[t]=1
        same=np.zeros(len(L),bool)
        if len(L)>2: same[1:-1]=(sd[1:-1]==sd[:-2])&(sd[1:-1]==sd[2:])
        for i,c in enumerate(L):
            if 120<=c[2]-c[1]+1<=1500 and not c[7] and r[i]>=0: out.append((c[4] or '',f'{a}|{sid}|{c[1]}',c[2]-c[1]+1,int(r[i]),bool(same[i]),bool(near[i]),L[i-1][4] if i else '',L[i+1][4] if i+1<len(L) else ''))
    pickle.dump(out,open(o,'wb'),4); return 1
if __name__=='__main__':
    F=[]; seen=set(); t0=time.time()
    for f in sorted(glob.glob(N+'/fna/*.fna.gz'))+sorted(glob.glob(N+'/fna2/*.fna.gz')):
        a=os.path.basename(f)[:-7]
        if a in seen: continue
        seen.add(a); g=f'{N}/gp/{a}.pk'; F.append((f,g if os.path.exists(g) else f'{N}/gpd/{a}.pk'))
    with Pool(2) as p:
        for i,r in enumerate(p.imap_unordered(one,F,chunksize=4)):
            if i%250==0: print(i,len(F),round(time.time()-t0),flush=True)
    print('DONE',flush=True)
