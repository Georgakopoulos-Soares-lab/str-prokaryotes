"group comparison of dominant repeat length in mNGS samples: python grp.py inf|gut meta.pkl col good bad"
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,os,numpy as np,pandas as pd; from scipy.stats import fisher_exact,mannwhitneyu
g=sys.argv[1]; L=pd.read_csv(g+'.csv')
def go(d,runcol,pid,good):
    d=d[[os.path.exists(f'{STR_WORK}/outcome/metagenomes/out/{r}.npz') for r in d[runcol]]].copy(); y=d[good].values.astype(bool); A=np.full((len(d),len(L)),-1,np.int8); div=[]; C5=np.zeros((len(d),len(L)),bool); M=np.zeros((len(d),len(L)),bool)
    for q,r in enumerate(d[runcol]):
        z=np.load(f'{STR_WORK}/outcome/metagenomes/out/{r}.npz'); i,k,c=z['i'],z['k'],z['c'].astype(int); t=np.bincount(i,c,minlength=len(L)); mx=np.zeros(len(L)); np.maximum.at(mx,i,c); o=np.lexsort((c,i)); top=np.zeros(len(L),int); top[i[o]]=k[o]; ok=(t>=4)&(mx>=.75*t); A[q,ok]=top[ok]; C5[q]=t>=10; M[q]=(t>=10)&(t-mx>=.2*t)&(t-mx>=3)
    print('samples',len(d),'good',y.sum(),'bad',(~y).sum()); sp=L.species.values; R=[]; T=[]
    for s in pd.unique(sp):
        J=np.nonzero(sp==s)[0]; n=(A[:,J]>=0).sum(1); cov=n>=100; T.append((s,int(cov.sum()),int((cov&y).sum()),int((cov&~y).sum()),int(np.median(n[cov])) if cov.any() else 0,))
        nn=C5[:,J].sum(1); u=nn>=50; f=M[:,J].sum(1)/np.maximum(nn,1); T[-1]+=(round(float(np.median(f[u&y])),4) if (u&y).sum()>4 else np.nan,round(float(np.median(f[u&~y])),4) if (u&~y).sum()>4 else np.nan,mannwhitneyu(f[u&y],f[u&~y])[1] if (u&y).sum()>4 and (u&~y).sum()>4 else np.nan)
    T=pd.DataFrame(T,columns='species covered good bad median_loci mixed_good mixed_bad p_mixed'.split()).sort_values('covered',ascending=False); print(T.head(22).to_string())
    for j in range(len(L)):
        v=A[:,j]; c=v>=0
        if (c&y).sum()<5 or (c&~y).sum()<5: continue
        u=np.bincount(v[c]).argmax(); x=c&(v!=u)
        if x.sum()<4: continue
        R.append((j,u,int((x&y).sum()),int((c&y).sum()),int((x&~y).sum()),int((c&~y).sum()),fisher_exact([[(x&~y).sum(),(c&~x&~y).sum()],[(x&y).sum(),(c&~x&y).sum()]])[1]))
    R=pd.DataFrame(R,columns='j usual chg_good n_good chg_bad n_bad p'.split()); 
    if len(R):
        s=R.p.sort_values(); m=len(s); R.loc[s.index,'q']=(s*m/np.arange(1,m+1))[::-1].cummin()[::-1]; R=R.merge(L,left_on='j',right_index=True); print(m,'tests, q<0.05:',(R.q<.05).sum(),'p<0.05',(R.p<.05).sum()); print(R.sort_values('p')[['species','unit','usual','chg_good','n_good','chg_bad','n_bad','p','q','where','gene','product']].head(12).round(4).to_string())
    return T,R
if __name__=='__main__':
    if g=='inf':
        m=pd.read_pickle('mali.pkl'); m=m[(m.study_group=='Very severe case')&(m.mb>=100)].copy(); m['good']=m.death.eq('No'); m=m.sort_values('mb',ascending=False).drop_duplicates('host_subject_id'); T,R=go(m,'run','host_subject_id','good')
    else: print(pd.read_pickle(STR_WORK+'/outcome/isolates/mg.pkl').query("bioproject=='PRJNA685168'").iloc[0])
