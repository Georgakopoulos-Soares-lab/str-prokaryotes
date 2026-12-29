
import os,re,gzip,pickle,glob,time,subprocess,collections,sys,numpy as np
from multiprocessing import Pool
N=sys.argv[1]; O=N+'/scr'; t0=time.time()
B='TCAG'; CT={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN')); tr=lambda s:''.join([CT.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)])
def arrays(s):
    a=np.frombuffer(s.encode(),np.uint8); out=[]
    for k in range(5,10):
        eq=np.r_[False,a[k:]==a[:-k],False]; d=np.flatnonzero(eq[1:]!=eq[:-1]); st,en=d[::2],d[1::2]; L=en-st
        for x,y in zip(st[L>=3*k],en[L>=3*k]):
            u=s[x:x+k]
            if 'N' in u or any(k%z==0 and u==u[:z]*(k//z) for z in (1,2,3,4) if z<k): continue
            out.append((int(x),int(y+k),k))
    return out
def one(x):
    f,g=x; a=os.path.basename(f)[:-7]
    if not os.path.exists(g): return a,[],[],0,0
    S={}
    for r in gzip.open(f,'rt').read().split('>')[1:]: h,q=r.split('\n',1); S[h.split()[0]]=re.sub('[^ACGT]','N',q.replace('\n','').upper())
    cds=pickle.load(open(g,'rb'))[1]; by=collections.defaultdict(list)
    for c in cds: by[c[0]].append(c)
    out=[]; na=0; ncd=len(cds)
    for sid,L in by.items():
        s=S.get(sid)
        if s is None: continue
        L.sort(key=lambda c:c[1]); st=np.array([c[1]-1 for c in L]); en=np.array([c[2] for c in L]); near=set()
        for p,q,k in arrays(s):
            j=int(np.searchsorted(st,p,'right')-1)
            if any(0<=t<len(L) and st[t]<=p and en[t]>=q for t in (j,j-1)): continue
            na+=1
            for t,d in ((j,p-en[j] if j>=0 else 1e9),(j+1,st[j+1]-q if j+1<len(L) else 1e9)):
                if 0<=t<len(L) and d<=300: near.add(t)
        for i,c in enumerate(L):
            if (c[4] or '').startswith('hypothetical') and 120<=c[2]-c[1]+1<=1500 and not c[7]:
                n=s[c[1]-1:c[2]]; p=tr(n if c[3]=='+' else rc(n)).rstrip('*')
                if '*' in p[1:]: continue
                ctx=(L[i-1][4] if i and L[i-1][3]==c[3] else '',L[i+1][4] if i+1<len(L) and L[i+1][3]==c[3] else ''); ctx=ctx if c[3]=='+' else ctx[::-1]
                out.append((f'{a}|{sid}|{c[1]}|{int(i in near)}',p,ctx))
    return a,out,na,ncd,1
if __name__=='__main__':
    F=[]; seen=set()
    for f in glob.glob(N+'/fna/*.fna.gz')+glob.glob(N+'/fna2/*.fna.gz'):
        a=os.path.basename(f)[:-7]
        if a in seen: continue
        seen.add(a); g=f'{N}/gp/{a}.pk'; F.append((f,g if os.path.exists(g) else f'{N}/gpd/{a}.pk'))
    ctx={}; ng=0; tot=0; nn=0; AR={}
    with open(O+'/hyp.faa','w') as h, Pool(2) as p:
        for a,out,na,ncd,ok in p.imap_unordered(one,F,chunksize=4):
            ng+=1; AR[a]=(na,ncd,ok)
            for n,q,c in out:
                h.write(f'>{n}\n{q}\n'); nn+=n.endswith('|1'); tot+=1
                if c[0] or c[1]: ctx[n]=c
            if ng%500==0: print(ng,tot,nn,round(time.time()-t0),flush=True)
    pickle.dump((ctx,AR),open(O+'/hypctx.pkl','wb')); print('genomes',ng,'unnamed',tot,'near',nn,flush=True)
    r=subprocess.run(f'mmseqs easy-linclust {O}/hyp.faa {O}/hc {O}/tmp --min-seq-id 0.3 -c 0.7 --cov-mode 0 --kmer-per-seq 60 --threads 2 -v 1',shell=True,capture_output=True,text=True); print(r.stdout[-500:],r.stderr[-500:],round(time.time()-t0))
