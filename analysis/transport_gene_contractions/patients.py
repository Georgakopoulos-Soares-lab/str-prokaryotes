# isolates of one patient, from the names used in each project
from load import *
import re,json
q=pd.read_pickle('g.pkl')
def pat(p,s,n):
    s,n=str(s),str(n)
    for pr,rx,src in (('PRJNA282164',r'(CF\d+)',s),('PRJNA1023362',r'(CFP\d+)_',s),('PRJNA750353',r'^(P\d+)$',s),('PRJNA1178731',r'^(A\d+)',s),('PRJNA1558474',r'^(P\d+)T',n),('PRJNA1280179',r'sbj(\d+)',s),('PRJNA1325058',r'(SCHI\d+)',s),('PRJNA761496',r'(SCHI\d+)',s),('PRJNA1330417',r'(SCHI\d+)',n),('PRJNA1360160',r'^(PA\d+)-',s),('PRJNA818324',r'^([ABC])\d',s),('PRJNA325248',r'^(\d{4})\.\d',s),('PRJNA325248',r'^(\d{4})$',s),('PRJNA325248',r'^PAC(\d+)[AB]$',s),('PRJNA791013',r'^(\d{3})',n),('PRJNA742527',r'^(CFRL18)',s),('PRJNA998417',r'^(AU\d+)',s)):
        if p==pr:
            m=re.search(rx,src)
            if m: return pr+':'+m[1]
    return None
A=q[chronic].copy(); A['pat']=[pat(*t) for t in zip(A.project,A.strain,A.sample_name)]; A['ix']=A.index; A['set']='assembly'; A['name']=A.strain.fillna(A.sample_name)
for n in ('mexB','pirA','mucA'): A[n]=O[A.ix,J[n]]
A=A[['set','ix','assembly','biosample','project','pat','name','collection_date','mexB','pirA','mucA']].rename(columns={'assembly':'acc'})
R=pd.read_csv(P+'6_Tables_CSV/Supplementary_Data_20_results_from_reads/P_aeruginosa_isolates.csv'); r=np.load(P+'7_Intermediate_files/reads/pseudomonas_reads.npz',allow_pickle=True); R['ix']=R.run.map({x:i for i,x in enumerate(r['run'])}); d=pd.read_pickle('sra_pseudomonas.pkl').drop_duplicates('acc').set_index('acc')
R=R[R.used&R.source.isin(['cystic fibrosis','bronchiectasis or COPD'])].join(d[['sample_name','collection_date_sam','jattr']],on='run'); JJ=R.jattr.map(json.loads); g1=lambda j,k:str(j[k][0] if isinstance(j[k],list) else j[k]) if k in j else ''
def pat2(r,j):
    p=r.bioproject; iso,host,st,sid=[g1(j,k) for k in('isolate_sam_ss_dpl100','host_sam','strain_sam_ss_dpl139','host_subject_id_sam')]
    if p=='PRJNA1182815': return p+':'+iso
    if p=='PRJNA800578': return p+':'+host
    if p=='PRJNA991306': return p+':'+iso
    if p=='PRJNA486465': return p+':1'
    if p=='PRJNA1280179': m=re.search(r'subject(\d+)',r.sample_name); return m and p+':'+m[1]
    if p=='PRJEB86999': m=re.match(r'PA(\d+)',iso); return m and p+':'+m[1]
    if sid and 'not' not in sid.lower() and 'miss' not in sid.lower(): return p+':'+sid
R['pat']=[pat2(a,b) for a,b in zip(R.itertuples(),JJ)]
B=R.assign(set='reads',acc=R.run,project=R.bioproject,name=R.sample_name,collection_date=[None if v is None else (v[0] if len(v) else None) for v in R.collection_date_sam])[A.columns]
B.to_pickle('B.pkl'); A.to_pickle('A.pkl'); C=pd.concat([A,B]).reset_index(drop=True)
KE,KS=r['kmer_ends'],r['kmer_steps']; km=lambda i: np.cumsum(KS[KE[i]:KE[i+1]].astype(np.int64))
def dist(a,b):
    if a.set!=b.set: return np.nan
    if a.set=='assembly':
        k=np.where(NB[a.ix]==b.ix)[0]
        if len(k): return float(z['distance'][a.ix,k[0]])
        k=np.where(NB[b.ix]==a.ix)[0]; return float(z['distance'][b.ix,k[0]]) if len(k) else np.nan
    x,y=km(a.ix),km(b.ix); j=len(np.intersect1d(x,y))/len(np.union1d(x,y)); return -np.log(2*j/(1+j))/31 if j else 1
rows=[]
for n in ('mexB','pirA'):
    for p,x in C[C.pat.notna()&C[n].isin([4,5])].groupby('pat'):
        c,i=x[x[n]==4],x[x[n]==5]
        if len(c) and len(x)>1:
            best=[]
            for a in c.itertuples():
                v=[(dist(a,b),b) for b in i.itertuples()]; v=[t for t in v if t[0]==t[0]]; best.append(min(v,key=lambda t:t[0])[0] if v else np.nan)
            rows.append((n,p,len(c),len(i),np.round(np.nanmin(best),5) if len(i) and not np.isnan(best).all() else np.nan))
W=pd.DataFrame(rows,columns='gene patient contracted intact nearest'.split()); W.to_pickle('W.pkl'); print(C.pat.nunique(),(C.groupby('pat').size()>1).sum())
