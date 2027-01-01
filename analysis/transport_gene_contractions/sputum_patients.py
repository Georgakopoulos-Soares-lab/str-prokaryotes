# contracted reads in sputum, counted by patient
import os,sys,re,json,numpy as np,pandas as pd
from sputum_summary import C,M,pos,jx
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
s=pd.read_pickle('spt/sel.pkl').drop_duplicates('acc').set_index('acc'); J=[json.loads(v) for v in s.loc[M.acc].jattr]; g=lambda j,k:(j[k][0] if isinstance(j[k],list) else j[k]) if k in j else None
RULE={'PRJEB32062':lambda n,j:str(g(j,'host_subject_id_sam')),'PRJNA861321':lambda n,j:n.split('-')[0],'PRJNA516870':lambda n,j:re.search(r'CF_(AB\w\d+)',n)[1]}; NOID=('PRJNA1182815','PRJEB111121')
M['patient']=[None if p in NOID else p+':'+RULE.get(p,lambda n,j:n)(n,j) for p,n,j in zip(M.bioproject,M.sample_name,J)]
d=C.sum(2); mj=np.where((d>=8)&(C.max(2)>=.8*d),C.argmax(2),-1)
for p in NOID:   # projects that do not name patients: samples with fewer than 20 different repeats are one strain
    I=np.where(M.bioproject==p)[0]
    if len(I)<2: M.loc[I,'patient']=p+':strain group 1'; continue
    D=np.zeros((len(I),)*2)
    for a in range(len(I)):
        for b in range(a): o=(mj[I[a]]>=0)&(mj[I[b]]>=0); D[a,b]=D[b,a]=(mj[I[a]]!=mj[I[b]])[o].sum()/max(o.sum(),1)*len(pos)
    l=fcluster(linkage(squareform(D),'average'),20,'distance'); M.loc[I,'patient']=[f'{p}:strain group {k}' for k in l]
los=C[:,:,2]/np.maximum(d,1); gn=C[:,:,4]/np.maximum(d,1); hit=(d>=8)&(los>=.1)&(C[:,:,2]>=3); gain=(d>=8)&(gn>=.1)&(C[:,:,4]>=3)
code=pd.factorize(M.patient)[0]; per=lambda h:np.array([len(np.unique(code[h[:,j]])) for j in range(h.shape[1])])
R=pd.DataFrame(dict(position=pos,samples_readable=(d>=8).sum(0),samples_with_loss=hit.sum(0),samples_with_gain=gain.sum(0),projects_with_loss=[M.bioproject[hit[:,j]].nunique() for j in range(len(pos))],patients_readable=per(d>=8),patients_with_loss=per(hit),patients_with_gain=per(gain)))
if __name__=='__main__':
    print(len(M),'samples',M.patient.nunique(),'patients',M.bioproject.nunique(),'projects',M.groupby('bioproject').patient.nunique().to_dict()); print({n:(R.patients_with_loss[j],R.samples_with_loss[j],R.projects_with_loss[j]) for n,j in jx.items()},'none',round((R.patients_with_loss==0).mean()*100,1)); print(R.sort_values('patients_with_loss',ascending=False).head(8).to_string())
