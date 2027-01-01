import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import numpy as np,pandas as pd,glob,sys,json
g=sys.argv[1]; L=pd.read_csv(f'{STR_WORK}/outcome/metagenomes/{g}.csv'); d=pd.read_pickle(STR_WORK+'/outcome/isolates/mg.pkl').set_index('acc'); n=L.groupby('species').size(); R=[]
for f in glob.glob(STR_WORK+'/outcome/metagenomes/out/*.npz'):
    r=f.split('/')[-1][:-4]
    z=np.load(f); t=np.bincount(z['i'],z['c'],minlength=len(L)); s=pd.DataFrame(dict(s=L.species,c1=t>0,c5=t>=5,m=t)).groupby('s').agg(c1=('c1','mean'),c5=('c5','sum'),m=('m','mean')); s['run']=r; s['proj']=d.bioproject[r]; s['gb']=float(z['bases'])/1e9; R.append(s.reset_index())
R=pd.concat(R); R.to_pickle(f'{STR_WORK}/outcome/metagenomes/dep_{g}.pkl')
for p,x in R.groupby('proj'):
    k=x.run.nunique(); print(p,k,'runs'); y=x[x.c1>.3].groupby('s').run.nunique().sort_values(ascending=False); w=x[x.c1>.8].groupby('s').run.nunique(); print({a:(b,int(w.get(a,0))) for a,b in y.head(14).items()})
