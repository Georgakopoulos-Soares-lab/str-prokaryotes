"""Independent gains and losses at every repeat of eight pathogens (input: assemblies read by src/clinscan.py and healthscan.py).
Writes 7_Intermediate_files/clinical/all_repeats_<species>.npz and repeat_events.csv.gz.   python 38_read.py <.cache folder> <output folder>"""
import sys,os,pickle,zlib,gzip,time,numpy as np,pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components
C,OUT=sys.argv[1:3]; os.makedirs(OUT,exist_ok=True); HH=C+'/health'; CL=C+'/clin'
SP={'sa':('S_aureus','NCTC 8325'),'sp':('S_pneumoniae','TIGR4'),'nm':('N_meningitidis','MC58'),'hi':('H_influenzae','Rd KW20'),'kq':('K_pneumoniae','HS11286'),'aq':('A_baumannii','ACICU'),'ng':('N_gonorrhoeae','FA 1090'),'pa':('P_aeruginosa','PAO1')}
def load(a):
    ids=[];O=[];SK=[];seen=set()
    for t in ([a] if a not in('kq','aq') else [a,{'kq':'kp','aq':'ab'}[a]]):
        with open(f'{HH}/{t}_scan.bin','rb') as h:
            while True:
                try: r=pickle.load(h)
                except Exception: break
                if r[0] in seen: continue
                seen.add(r[0]); ids.append(r[0]); O.append(np.frombuffer(zlib.decompress(r[1]),np.uint8)); SK.append(np.frombuffer(r[2],np.uint32))
    return np.array(ids),np.array(O),SK
def knn(SK,K=20,fmin=.003):
    u,c=np.unique(np.concatenate(SK),return_counts=True); n=len(SK); keep=u[(c>=max(3,fmin*n))&(c<=n-3)]; X=np.zeros((n,len(keep)),np.float32)
    for r,s in enumerate(SK):
        p=np.searchsorted(keep,s); p[p==len(keep)]=0; X[r,p[keep[p]==s]]=1
    sz=X.sum(1); idx=np.zeros((n,K),np.int32)
    for a in range(0,n,1000):
        G=X[a:a+1000]@X.T; J=1-G/np.maximum(sz[a:a+1000,None]+sz[None]-G,1); J[np.arange(len(J)),np.arange(a,a+len(J))]=9
        q=np.argpartition(J,K,1)[:,:K]; w=np.take_along_axis(J,q,1); idx[a:a+1000]=np.take_along_axis(q,np.argsort(w,1),1)
    return idx
def origins(ch,NB,k=5):
    I=np.flatnonzero(ch)
    if len(I)<2: return len(I)
    nb=NB[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I)); return connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False)[0]
ALL=[]
for a,(name,ref) in SP.items():
    t=time.time(); H=CL if a in('ng','pa') else HH; L=pd.read_pickle(f'{H}/{a}_L.pkl').reset_index(drop=True); G=pd.read_pickle(f'{H}/{a}_G.pkl').reset_index(drop=True)
    if a in ('ng','pa'): z=np.load(f'{OUT}/repeat_lengths_{name}.npz'); ids,O,NB=z['assembly'],z['lengths'],z['neighbors'][:,:20]
    else: ids,O,SK=load(a); NB=knn(SK); del SK
    assert O.shape[1]==len(L),(name,O.shape,len(L))
    if a=='pa': print(G.columns.tolist(),L.columns.tolist())
    G=G.sort_values('s').reset_index(drop=True); pc='prod' if 'prod' in G else 'product'; st=G.s.values; rows=[]
    u=np.zeros(len(L),int); minor=np.zeros(len(L)); okr=np.zeros(len(L))
    for j in range(len(L)): b=np.bincount(O[O[:,j]<250,j],minlength=250); u[j]=b.argmax(); s=b.sum(); okr[j]=s/len(O); minor[j]=1-b.max()/s if s else 0
    m=(okr>.8)&(minor<.01)&(L.k.values==1); W=O[:,m]; odd=((W<250)&(W!=u[m][None])).sum(1); q=odd<=15
    for j,(s,e,k) in enumerate(zip(L.s,L.e,L.k)):
        i=np.searchsorted(st,s+1,'right')-1; g=next((x for x in (i,i-1) if x>=0 and G.e.values[x]>=s+1),None)
        if okr[j]<.5: continue
        w=O[:,j].astype(int); ok=(w<250)&q; lo=ok&(w<u[j]); hi=ok&(w>u[j]); d=w-u[j]
        fs=lambda x: origins(x&(d%3!=0),NB); rel=np.nan
        if g is not None: gl=G.e[g]-G.s[g]+1; rel=(s+1-G.s[g])/gl if G.st[g]=='+' else (G.e[g]-e)/gl
        rows.append((name,s,e,k,L.u[j],u[j]/k,ok.sum(),origins(lo,NB),origins(hi,NB),fs(lo),fs(hi),int(lo.sum()),int(hi.sum()),minor[j],G.gene[g] if g is not None else '',G.tag[g] if g is not None else '',G[pc][g] if g is not None else '',rel))
    R=pd.DataFrame(rows,columns='species start end k unit usual genomes loss gain loss_fs gain_fs n_shorter n_longer minor gene tag product rel'.split()); ALL.append(R)
    if a not in('ng','pa'): np.savez_compressed(f'{OUT}/all_repeats_{name}.npz',assembly=ids,lengths=O,neighbors=NB.astype(np.int32),unusual=odd,start=L.s.values,end=L.e.values,unit=L.u.values.astype(str))
    print(name,'genomes',len(ids),'kept',int(q.sum()),'repeats',len(R),'in genes',int((R.gene!='').sum()),'losses',int(R.loss.sum()),'gains',int(R.gain.sum()),round(time.time()-t),flush=True); del O,NB
pd.concat(ALL).to_csv(f'{OUT}/repeat_events.csv.gz',index=False)
