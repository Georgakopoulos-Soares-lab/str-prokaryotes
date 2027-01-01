import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.path.insert(0,STR_WORK+'/outcome/isolates'); import pickle,pandas as pd,numpy as np; from lib import mh; from scan2 import cmh; from scipy.stats import norm,fisher_exact
R=pickle.load(open(STR_WORK+'/outcome/other_species/syn.pkl','rb')); U=pd.read_pickle(STR_WORK+'/outcome/other_species/U.pkl'); U.index=U.index if U.index[0] in R else U.acc
def v(a,k,i): 
    x=R[a].get(k); return x[i] if x and x[0]=='ok' and x[2]>=3 and x[5]>=180 else np.nan
for k,nm in(('HP0725','A'),('HP0722','B')):
    U[nm+'rep']=[v(a,k,2) for a in U.index]; U[nm+'on']=[np.nan if np.isnan(v(a,k,2)) else (v(a,k,3)>=min(100,v(a,k,5)//3-3)) for a in U.index]
def test(q,k,c,ct,out=True):
    z=q[q.g.isin(c+ct)&q[k].notna()].copy(); z['x']=z[k].astype(bool); z['y']=z.g.isin(c).astype(int); r=[f"{z.x[z.y==1].sum()}/{(z.y==1).sum()} v {z.x[z.y==0].sum()}/{(z.y==0).sum()}"]
    for s in(['proj'],['proj','cag'],['country'],['proj','pop']):
        z['s']=z[s].astype(str).agg('|'.join,axis=1); o,e,vv,_,_=cmh(z.y.values,z.x.values,pd.factorize(z.s)[0]); m=mh(z,'y','x','s'); r.append((s[-1],*map(float,m),round(2*norm.sf(abs(o-e)/vv**.5),4)))
    return r
if __name__=='__main__':
  for k in('Aon','Bon','sabB'):
    print(k,U.groupby('g')[k].agg(['sum','count']).T.to_string())
    for nm,c in(('cancer',['cancer']),('ulcer',['ulcer']),('meta',['metaplasia'])): print('  ',nm,test(U,k,c,['gastritis','control']))
  z=U[U.Bon.notna()&U.g.isin(['cancer','gastritis','control'])]; z=z.assign(c=z.g=='cancer'); print(z.groupby(['proj','country','c']).Bon.agg(['sum','count']).unstack().dropna().to_string()); print(z.groupby('c').Brep.value_counts().unstack(0).to_string()); print(pd.crosstab(z.c,z.clone.nunique()), z.clone.nunique(),len(z))
  U.to_pickle(STR_WORK+'/outcome/other_species/U2.pkl')
