import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.path.insert(0,STR_WORK+'/outcome/isolates'); import pickle,pandas as pd,numpy as np; from lib import mh; from scan2 import cmh; from scipy.stats import norm
R=pickle.load(open(STR_WORK+'/outcome/other_species/sab.pkl','rb')); U=pd.read_pickle(STR_WORK+'/outcome/h_pylori/U3.pkl')
def st(r,k):
    L=[x for x in r.get(k,[]) if x['rep']]
    return np.nan if not L else any(x['on'] for x in L)
U['sabA']=[st(R.get(a,{}),'HP0725') for a in U.index] if U.index[0] in R else [st(R.get(a,{}),'HP0725') for a in U.acc]
ix=U.index if U.index[0] in R else U.acc
U['sabB']=[st(R.get(a,{}),'HP0722') for a in ix]; U['any']=[np.nan if pd.isna(a) and pd.isna(b) else bool(a is True or b is True or a==1 or b==1) for a,b in zip(U.sabA,U.sabB)]
U['has']=U.sabA.notna()
for k in('sabA','sabB','any','has'):
    q=U[U[k].notna()]; print('\n',k,q.groupby('g')[k].agg(['sum','size','mean']).to_string())
    for nm,c,ct in(('cancer',['cancer'],['gastritis','control']),('cancer+meta',['cancer','metaplasia'],['gastritis','control']),('ulcer',['ulcer'],['gastritis','control']),('cancer v ulcer',['cancer'],['ulcer']),('meta',['metaplasia'],['gastritis','control'])):
        z=q[q.g.isin(c+ct)].copy(); z['x']=z[k].astype(bool); z['y']=z.g.isin(c).astype(int); r=[]
        for s in(['proj'],['proj','cag'],['country']):
            z['s']=z[s].astype(str).agg('|'.join,axis=1); o,e,v,_,_=cmh(z.y.values,z.x.values,pd.factorize(z.s)[0]); m=mh(z,'y','x','s'); r.append((s,m,round(2*norm.sf(abs(o-e)/v**.5),4)))
        print(nm,len(z),r)
U.to_pickle(STR_WORK+'/outcome/other_species/U.pkl')
