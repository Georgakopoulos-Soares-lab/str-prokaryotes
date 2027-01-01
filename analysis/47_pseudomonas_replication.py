"""Which five-base G/C repeats lose a base in the P. aeruginosa isolates that exist only as raw reads? (Supplementary Fig. 30e-g, Supplementary Data 20)

A complete program: python 47_pseudomonas_replication.py WORK_FOLDER [data folder] [output folder]
WORK_FOLDER is that of script 46, or 7_Intermediate_files/reads, which holds its results in one file (pseudomonas_reads.npz). One minute.
A length is accepted if at least five reads span the repeat and at least 80% of them agree. Independent origins are counted as in script 32: isolates with the change share an origin if one is
among the five closest isolates of the other (shared 31-mers, one in 1,500 sampled by hash value).
"""
import sys,os,numpy as np,pandas as pd
from scipy import sparse,stats
from scipy.sparse.csgraph import connected_components
W=sys.argv[1]; A=sys.argv[2] if len(sys.argv)>2 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); OUT=sys.argv[3] if len(sys.argv)>3 else 'new_results/pseudomonas_reads'; os.makedirs(OUT,exist_ok=True)
S16=A+'/3_Supplementary_Data/Supplementary_Data_16_clinical_contractions.xlsx'; NAMED={'mexB':473785,'pirA':1019499,'mucA':832338}
PK=(W if os.path.isdir(W) else '')+'/pseudomonas_reads.npz'
if os.path.isdir(W+'/scan'):   # collect the files of script 46 into one: counts by isolate, repeat and length (2-9 bp), and the sampled 31-mers as numbers in a common list
    d=pd.read_csv(W+'/selected.csv.gz').drop(columns='o',errors='ignore'); d=d[[os.path.exists(f'{W}/scan/{r}.npz') for r in d.run]].reset_index(drop=True); L=pd.read_csv(W+'/loci.tsv',sep='\t',header=None)[0].values; C=[];K=[];B=[]
    for r in d.run: z=np.load(f'{W}/scan/{r}.npz'); C.append(z['counts']); K.append(np.unique(z['kmers'])); B.append(float(z['bases']))
    c=np.unique(np.concatenate(K),return_inverse=True)[1]; e=np.cumsum([0]+[len(k) for k in K]); step=c.astype(np.int64); step[1:]-=c[:-1]; np.savez_compressed(PK,run=np.array(d.run.tolist(),'U'),biosample=np.array(d.biosample.tolist(),'U'),bioproject=np.array(d.bioproject.fillna('').tolist(),'U'),source=np.array(d.source.tolist(),'U'),position=L,bases=np.array(B),counts=np.array(C),kmer_ends=e,kmer_steps=step.astype(np.int32))
z=np.load(PK); d=pd.DataFrame({k:z[k] for k in ('run','biosample','bioproject','source')}); L=z['position']; C=z['counts']; B=z['bases']; k_=np.cumsum(z['kmer_steps'].astype(np.int64)); K=[k_[i:j] for i,j in zip(z['kmer_ends'][:-1],z['kmer_ends'][1:])]; g=pd.read_excel(S16,sheet_name='P aeruginosa gene repeats').set_index('position').loc[L].reset_index()
n=C.sum(2); top=C.max(2); w=np.where((n>=5)&(top>=.8*np.maximum(n,1)),C.argmax(2)+2,0); mixed=((n>=5)&(top<.8*n)).mean(1)
d['bases']=B; d['kmers']=[len(k) for k in K]; d['repeats_read']=(w>0).mean(1).round(4); d['repeats_mixed']=mixed.round(4); d['median_reads']=np.median(n,1); d['mucA'],d['pirA'],d['mexB']=(w[:,np.where(L==NAMED[k])[0][0]] for k in ('mucA','pirA','mexB'))
med=np.median(d.kmers[d.repeats_read>.9]); d['used']=(d.repeats_read>=.7)&(d.repeats_mixed<=.01)&d.kmers.between(.8*med,1.25*med); print(len(d),'read; used',d.used.sum()); print(d.groupby('source').used.agg(['size','sum']).to_string())
keep=np.where(d.used)[0]; w=w[keep]; q=d.iloc[keep].reset_index(drop=True); u=np.unique(np.concatenate([K[i] for i in keep]),return_inverse=True)[1]; row=np.repeat(np.arange(len(keep)),[len(K[i]) for i in keep]); X=sparse.csr_matrix((np.ones(len(u),np.float32),(row,u))); size=np.asarray(X.sum(1)).ravel(); NB=np.zeros((len(keep),5),int)
for a in range(0,len(keep),500):
    I=(X[a:a+500]@X.T).toarray(); J=I/(size[a:a+500,None]+size[None]-I); J[np.arange(len(J)),np.arange(a,a+len(J))]=-1; NB[a:a+500]=np.argsort(-J,1)[:,:5]
def origins(ch):
    I=np.where(ch)[0]
    if not len(I): return 0,I,np.array([],int)
    nb=NB[I]; e=ch[nb]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I)); a=np.repeat(I,5).reshape(-1,5)[e]; m,l=connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False); return m,I,l
chronic=q.source.isin(['cystic fibrosis','bronchiectasis or COPD']).values
R=pd.DataFrame(dict(position=L,gene=g.gene,locus_tag=g.locus_tag if 'locus_tag' in g else '',readable=(w>0).mean(0).round(3),losses_chronic=[origins((w[:,j]==4)&chronic)[0] for j in range(len(L))],losses_other=[origins((w[:,j]==4)&~chronic)[0] for j in range(len(L))],gains_chronic=[origins((w[:,j]==6)&chronic)[0] for j in range(len(L))],gains_other=[origins((w[:,j]==6)&~chronic)[0] for j in range(len(L))]))
R['rank_chronic']=R.losses_chronic.rank(ascending=False,method='min').astype(int); R=R.sort_values(['losses_chronic','losses_other'],ascending=[False,True]); print(R.head(12).to_string()); print('median losses chronic',R.losses_chronic.median())
rest=R[~R.gene.isin(NAMED)&(R.losses_chronic+R.losses_other>=5)]; s=rest.losses_chronic.sum()/(rest.losses_chronic+rest.losses_other).sum(); print(len(rest),'other repeats with five or more losses, share in chronic %.2f'%s)
out=[]
for k,p in NAMED.items():
    r=R[R.position==p].iloc[0]; j=np.where(L==p)[0][0]; pv=stats.binomtest(int(r.losses_chronic),int(r.losses_chronic+r.losses_other),s,alternative='greater').pvalue if r.losses_chronic+r.losses_other else np.nan
    m,I,l=origins((w[:,j]==4)&chronic); x=q.iloc[I].assign(origin=l); wn=w[NB[:,0]]; other=((w!=wn)&(w>0)&(wn>0)&(np.arange(len(L))!=j)&(L!=NAMED['mucA'])).sum(1)   # repeats that differ from the closest isolate
    row=dict(gene=k,position=p,rank=int(r.rank_chronic),losses_chronic=int(r.losses_chronic),losses_other=int(r.losses_other),binomial_p=pv,projects=x.bioproject.nunique())
    for t in ('cystic fibrosis','bronchiectasis or COPD','other infections','environment'): v=w[(q.source==t).values,j]; row[t+', contracted']=int((v==4).sum()); row[t+', read']=int((v>0).sum())
    few=other<=2; v=w[:,j]; a,b,c,e=((v==4)&few&chronic).sum(),((v>0)&(v!=4)&few&chronic).sum(),((v==4)&few&~chronic).sum(),((v>0)&(v!=4)&few&~chronic).sum(); row.update({'few other changes, chronic':f'{a} of {a+b}','few other changes, other':f'{c} of {c+e}','few_p':stats.fisher_exact([[a,b],[c,e]])[1]}); out.append(row)
T=pd.DataFrame(out); print(T.T.to_string())
d.to_csv(OUT+'/isolates.csv.gz',index=False); R.to_csv(OUT+'/repeats.csv',index=False); T.to_csv(OUT+'/named.csv',index=False)
