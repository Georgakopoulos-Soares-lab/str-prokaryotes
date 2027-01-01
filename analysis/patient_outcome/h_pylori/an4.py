import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,numpy as np,pandas as pd,pickle; sys.path.insert(0,STR_WORK+'/outcome/isolates'); from lib import mh; from scan2 import cmh; from scipy.stats import norm; from scipy.cluster.hierarchy import linkage,fcluster; from scipy.spatial.distance import squareform
U=pd.read_pickle('U.pkl'); D=pd.read_pickle('D2.pkl'); D['on']=D.on; U=D.sort_values('n').drop_duplicates(['proj','clone','g']).copy(); U['cag']=U.cagA>.5; R,I=pickle.load(open('phase2.pkl','rb')); out=[]
for k in I:
    U['x']=pd.Series({a:o[k][0] for a,o in R.items() if k in o}); 
    for nm,c in (('ulcer or cancer',['cancer','ulcer']),('cancer',['cancer']),('ulcer',['ulcer'])):
        q=U[U.g.isin(c+['gastritis','control'])&U.x.notna()].copy(); q['x']=q.x.astype(bool); q['y']=q.g.isin(c).astype(int); r=[k,I[k][0],I[k][1][:40],nm,len(q),round(q.x[q.y==1].mean(),3),round(q.x[q.y==0].mean(),3)]
        for s in (['proj'],['proj','cag']):
            o,e,v,_,_=cmh(q.y.values,q.x.values,pd.factorize(q[s].astype(str).agg('|'.join,axis=1))[0]); m=mh(q,'y','x',s); r+=[*(round(float(z),2) for z in m[:3]),2*norm.sf(abs(o-e)/v**.5) if v>0 else np.nan]
        out.append(r)
d=pd.DataFrame(out,columns='locus gene product case n on_case on_ctl OR lo hi p ORc loc hic pc'.split())
for t,g in d.groupby('case'): s=g.p.sort_values(); m=len(s); d.loc[s.index,'q']=(s*m/np.arange(1,m+1))[::-1].cummin()[::-1]
d.to_csv('phase_res.csv',index=False); print(d.sort_values(['case','p']).round(4).to_string())
