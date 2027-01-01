import numpy as np,pandas as pd
from scipy.stats import fisher_exact,mannwhitneyu
L=pd.read_csv('inf.csv'); print(L.columns.tolist()); d=pd.read_pickle('dfu.pkl'); d['good']=d.outcome.eq('Healed'); d=d[d.outcome.ne('Other')]; d['visit']=d.visit.astype(int)
Z={r:np.load(f'out/{r}.npz') for r in d.run}
for sp in ('Staphylococcus_aureus','Pseudomonas_aeruginosa','Streptococcus_agalactiae','Alcaligenes_faecalis'):
    J=np.nonzero((L.species==sp).values)[0]; a,b=J[0],J[-1]+1; assert len(J)==b-a; H={}
    for r in d.run:
        z=Z[r]; k=(z['i']>=a)&(z['i']<b); h=np.zeros((b-a,40),int); h[z['i'][k]-a,z['k'][k]]=z['c'][k]; H[r]=h
    s=d.assign(n=[int((H[r].sum(1)>=5).sum()) for r in d.run]); s=s[s.n>=100].sort_values(['patient_id','visit']); G={}
    for r in s.run: h=H[r]; t=h.sum(1); m=h.argmax(1); G[r]=np.where((t>=4)&(h.max(1)>=.75*t),m,-1)
    # one call per patient at the first sample that covers it
    P=s.drop_duplicates('patient_id').set_index('patient_id'); X=np.full((len(P),b-a),-1)
    for i,p in enumerate(P.index):
        for r in s[s.patient_id==p].run[::-1]: g=G[r]; X[i]=np.where(g>=0,g,X[i])
    y=P.good.values; print('\n',sp,'patients',len(P),'healed',y.sum(),'loci called per patient',np.median((X>=0).sum(1))); R=[]
    for j in range(b-a):
        v=X[:,j]; c=v>=0
        if c.sum()<8 or (~y[c]).sum()<2: continue
        u=np.bincount(v[c]).argmax(); x=(v!=u)&c
        if x.sum()<2: continue
        R.append((j,int(c.sum()),u,int((x&y).sum()),int((c&y).sum()),int((x&~y).sum()),int((c&~y).sum()),fisher_exact([[(x&~y).sum(),(c&~x&~y).sum()],[(x&y).sum(),(c&~x&y).sum()]])[1]))
    R=pd.DataFrame(R,columns='j n usual chg_heal n_heal chg_bad n_bad p'.split())
    if len(R): R=R.merge(L.iloc[a:b].reset_index(drop=True),left_on='j',right_index=True); print(len(R),'testable repeats; smallest p',R.p.min(),'Bonferroni',min(1,R.p.min()*len(R))); print(R.sort_values('p').head(6).iloc[:,:18].to_string()[:1800]); R.to_csv(f'dfu_{sp}.csv',index=False)
    # changes between visits
    Q=[]
    for p,q in s.groupby('patient_id'):
        q=q[~q.visit.duplicated()]
        if len(q)<2: continue
        ch=n=0
        for r1,r2 in zip(q.run[:-1],q.run[1:]): c=(G[r1]>=0)&(G[r2]>=0); n+=c.sum(); ch+=(c&(G[r1]!=G[r2])).sum()
        if n>=50: Q.append((p,q.good.iloc[0],len(q),n,ch,1000*ch/n))
    Q=pd.DataFrame(Q,columns='patient healed visits compared changed per1000'.split()); print(Q.to_string())
