import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import warnings; warnings.filterwarnings("ignore")
import sys; sys.path.insert(0,STR_WORK+'/outcome/isolates'); import pickle,glob,collections,re,pandas as pd,numpy as np; from lib import mh; from scan2 import cmh; from scipy.stats import norm
def load(sel,ref,out):
    d=pd.read_pickle(sel).set_index('acc'); K,ML=pickle.load(open(ref,'rb')); R={}
    for t in K: t['open']=max(next((q-f for q in range(f,len(t['body'])-2,3) if t['body'][q:q+3] in('TAA','TAG','TGA')),600) for f in range(3))
    for f in glob.glob(out+'.?'): R.update(pickle.load(open(f,'rb')))
    d=d[d.index.isin(R)].copy(); al=[R[a][1] for a in d.index]
    # clone: greedy grouping round the commonest types, sharing all but three genes at least
    nl=len(ML); C=collections.Counter(tuple(x) for x in al if sum(v is not None for v in x)>=nl-2); F=[]; lab={}
    for t,_ in C.most_common():
        best=max(((sum(a==b and a is not None for a,b in zip(t,f)),-i) for i,f in enumerate(F)),default=(0,0))
        if best[0]>=max(4,nl-3): lab[t]=-best[1]
        else: F.append(t); lab[t]=len(F)-1
    d['cc']=[lab.get(tuple(x),-1) for x in al]; d['st']=[str(x) for x in al]
    for i,t in enumerate(K):
        x=[R[a][0].get(i) for a in d.index]; d[f'n{i}']=[v[0] if v else np.nan for v in x]; d[f'on{i}']=[np.nan if not v or not v[3] else float(v[1]>=.85*t['p'] and v[2]>=.8*min(t['open'],300)) for v in x]
    return d,K,R
def test(d,col,case,ctl,strata):
    z=d[d.g.isin(case+ctl)&d[col].notna()].copy(); z['x']=z[col]>0; z['y']=z.g.isin(case).astype(int); z['s']=z[strata].astype(str).agg('|'.join,axis=1); o,e,v,_,_=cmh(z.y.values,z.x.values,pd.factorize(z.s)[0]); m=mh(z,'y','x','s'); c=(z.y==1)
    return [int(z.x[c].sum()),int(c.sum()),int(z.x[~c].sum()),int((~c).sum()),*map(float,m[:3]),m[3],2*norm.sf(abs(o-e)/v**.5) if v>0 else np.nan]
def scan(d,K,case,ctl,S,lo=.03):
    r=[]
    for i,t in enumerate(K):
        if t['open']<300: continue
        o=d[f'on{i}'].dropna()
        if len(o)<.05*len(d) or not lo<o.mean()<1-lo: continue
        r.append([i,t['k'],t['gene'] or t['prod'][:34],t['tract'][:8],len(o),*test(d,f'on{i}',case,ctl,S)])
    r=pd.DataFrame(r,columns='i locus gene tract n on1 n1 on0 n0 OR lo hi ninf p'.split()); s=r.p.sort_values(); m=len(s); r['q']=(s*m/np.arange(1,m+1))[::-1].cummin()[::-1]; return r.sort_values('p')
