import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,pickle,numpy as np,pandas as pd; sys.path.insert(0,STR_WORK+'/outcome/isolates'); from lib import mh
from scipy.sparse import csr_matrix; from scipy.sparse.csgraph import connected_components
from scipy.cluster.hierarchy import linkage,fcluster; from scipy.spatial.distance import squareform; from scipy.stats import norm
def dist(K):
    u,i=np.unique(np.concatenate(K),return_inverse=True); n=np.array([len(k) for k in K]); M=csr_matrix((np.ones(len(i),np.float32),(np.repeat(np.arange(len(K)),n),i)),shape=(len(K),len(u))); I=(M@M.T).toarray(); J=I/(n[:,None]+n[None]-I); D=np.where(J>0,-np.log(np.maximum(2*J/(1+J),1e-9))/31,1); np.fill_diagonal(D,0); return np.minimum(np.maximum(D,D.T),1)
def cmh(y,x,st):
    "score test within strata: O-E, variance"
    O=E=V=0.;use=0;ev=0
    for s in np.unique(st):
        k=st==s; n=k.sum(); m=y[k].sum(); a=x[k].sum()
        if n<2 or m in(0,n) or a in(0,n): continue
        O+=(x[k]&(y[k]==1)).sum(); E+=a*m/n; V+=a*(n-a)*m*(n-m)/(n*n*(n-1)); use+=a; ev+=n
    return O,E,V,use,ev
if __name__=='__main__':
    sp=sys.argv[1]; C=pd.read_pickle(f'{STR_WORK}/outcome/isolates/C_{sp}.pkl'); A=np.load(f'{STR_WORK}/outcome/isolates/A_{sp}.npz')['A']; K=pickle.load(open(f'{STR_WORK}/outcome/isolates/K_{sp}.pkl','rb')); L=pd.read_csv(f'{STR_WORK}/outcome/isolates/loci_{sp}.csv')
    n=np.array([len(k) for k in K]); ok=(n>np.median(n)*.6)&(n<np.median(n)*1.6)&((A>=0).mean(1)>.3); print(sp,'usable',ok.sum(),'of',len(ok)); C=C[ok].reset_index(drop=True); A=A[ok]; K=[k for k,o in zip(K,ok) if o]
    D=dist(K); far=np.median(D,1); print('median distance',np.percentile(D,[1,10,50,90]).round(4)); cl=fcluster(linkage(squareform(D,checks=False),'average'),.004,'distance'); C['clone']=cl; print('clones',len(set(cl)),'largest',pd.Series(cl).value_counts().head(5).tolist())
    np.savez_compressed(f'{STR_WORK}/outcome/isolates/D_{sp}.npz',D=D.astype(np.float32)); C.to_pickle(f'{STR_WORK}/outcome/isolates/C2_{sp}.pkl'); np.savez_compressed(f'{STR_WORK}/outcome/isolates/A2_{sp}.npz',A=A)
    y=C.death.values.astype(int); pr=pd.factorize(C.project)[0]; pc=pd.factorize(C.project+'_'+C.clone.astype(str))[0]; R=[]
    for j in range(A.shape[1]):
        v=A[:,j]; c=v>=0
        if c.sum()<30: continue
        u=np.bincount(v[c]).argmax(); x=c&(v!=u)
        if x.sum()<8: continue
        for d,w in (('any',x),('shorter',c&(v<u)),('longer',c&(v>u))):
            if w.sum()<8: continue
            q=c&((v==u)|w); o=cmh(y[q],w[q],pr[q]); r=cmh(y[q],w[q],pc[q]); R.append((j,d,u,int(w.sum()),int(y[w].sum()),o[0]-o[1],o[2],r[0]-r[1],r[2],r[3]))
    R=pd.DataFrame(R,columns='locus change usual n deaths OE V OEc Vc nc'.split()); R['z']=R.OE/np.sqrt(R.V.where(R.V>0)); R['zc']=R.OEc/np.sqrt(R.Vc.where(R.Vc>0)); R['p']=2*norm.sf(abs(R.z)); R['pc']=2*norm.sf(abs(R.zc))
    for a,b in(('p','q'),('pc','qc')):
        s=R[a].dropna().sort_values(); m=len(s); R[b]=(s*m/np.arange(1,m+1))[::-1].cummin()[::-1].clip(upper=1)
    R=R.join(L[['gene','locus','unit','usual_ref','place','product','position']].rename(columns={'locus':'tag'}),on='locus'); R.to_csv(f'{STR_WORK}/outcome/isolates/res_{sp}.csv',index=False)
    print(len(R),'tests; within study q<0.05:',(R.q<.05).sum(),'; within study and clone q<0.05:',(R.qc<.05).sum()); f=['gene','tag','unit','usual','change','n','deaths','z','q','nc','zc','pc','qc','product']; print(R.sort_values('p')[f].head(12).round(3).to_string()); print(R[R.Vc>.8].sort_values('pc')[f].head(10).round(3).to_string())
