"""5' ends just before the right hairpin arm: native (TEX-) versus exonuclease treated (TEX+) libraries of B. thetaiotaomicron, against the same window in ordinary genes"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,feat as F,numpy as np,pandas as pd
a='GCF_000011065.1'; t=pd.read_csv(R.C+'/bt_geo.csv'); 
mn=[r for r in t[t.title.str.match('WT rep. (ELP|MLP|stat)')|t.title.str.contains('noTEX')].acc if os.path.exists(f'{R.C}/frag/{a}.{r}.npz')]
pl=[r for r in t[t.title.str.contains('WT TEX rep|- TEX')].acc if os.path.exists(f'{R.C}/frag/{a}.{r}.npz')]
g,T=F.triples(a); g=g.copy(); size={k:len(v) for k,v in R.fasta(a).items()}
W=(('stop',-35,36),('coding',None,-35))
out={}
for run in mn+pl:
    z,info=F.load(f'{R.C}/frag/{a}.{run}.npz'); rev,sf,raw=F.orient(z,g); ref=[str(x) for x in z['ref']]; res={}
    for k,c in enumerate(ref):
        for sd in '+-':
            m=(z['c']==k)&(rev==(sd=='-')); p=z['s'][m] if sd=='+' else z['e'][m]-1
            cs=np.r_[0,np.cumsum(np.bincount(p,minlength=size[c]+1))]; q=g[(g.seq==c)&(g.strand==sd)]
            def w(lo,hi):
                lo=np.clip(lo,0,size[c]);hi=np.clip(hi,0,size[c]); return cs[hi]-cs[lo]
            s,e=q.start.values,q.end.values
            x=(w(e-35,e+36),w(s,e-35)) if sd=='+' else (w(s-36,s+35),w(s+35,e))
            for i,u,v in zip(q.index,*x): res[i]=(u,v)
    r=pd.DataFrame.from_dict(res,orient='index',columns=['stop','cod']); out[run]=r; print(run,run in mn,round(sf,2),int(r.cod.sum()),flush=True)
pd.to_pickle((g,T,mn,pl,out),R.C+'/tex.pkl')
