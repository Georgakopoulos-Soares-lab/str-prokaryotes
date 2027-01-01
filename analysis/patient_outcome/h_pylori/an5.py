import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,numpy as np,pandas as pd,pickle; sys.path.insert(0,STR_WORK+'/outcome/isolates'); from lib import mh; from scan2 import cmh; from scipy.stats import norm; from scipy.cluster.hierarchy import linkage,fcluster; from scipy.spatial.distance import squareform
D=pd.read_pickle('D2.pkl'); S=pickle.load(open('oip.pkl','rb')); d=np.load('d.npy').astype(float); D['pop']=fcluster(linkage(squareform(np.minimum(d,d.T),checks=False),'average'),12,'maxclust'); D['country']=D.country.replace('','?'); D['cag']=D.cagA>.5; D['len']=pd.Series({a:r[2] for a,r in S.items() if r[0]=='ok' and r[1]>.85})
print(np.histogram(D.len.dropna(),[0,20,30,40,50,60,70,80,90,100,125,150,200,250,280,320,400]))
def t(q,s):
    o,e,v,_,_=cmh(q.y.values,q.x.values,pd.factorize(q[s].astype(str).agg('|'.join,axis=1))[0]); m=mh(q,'y','x',s); return '%.2f (%.2f-%.2f) n=%d p=%.2g'%(*m[:3],m[3],2*norm.sf(abs(o-e)/v**.5))
for nm,cut in (('repeat in frame',80),('full length',250)):
    D['x']=(D.len>=cut).where(D.len.notna()); U=D[D.x.notna()].sort_values('n').drop_duplicates(['proj','clone','g']).copy(); U['x']=U.x.astype(bool); print('\n==',nm,len(U)); print(U.groupby('g').x.agg(['sum','size','mean']).round(3).T.to_string()); 
    for ctl in (['gastritis','control'],['gastritis']):
        for c in (['cancer','ulcer'],['cancer'],['ulcer'],['metaplasia']):
            q=U[U.g.isin(c+ctl)].copy(); q['y']=q.g.isin(c).astype(int); print('+'.join(c),'v','+'.join(ctl)); [print('    ',s,t(q,s)) for s in (['proj'],['proj','country'],['proj','pop'],['proj','cag'],['proj','pop','cag'])]
    if cut==80: U.to_pickle('U3.pkl')
