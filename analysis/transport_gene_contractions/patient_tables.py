# tables of patients, dated isolates and repeats
from load import *
LAB=['PRJNA788460','PRJNA990946','PRJNA998576']
C=pd.concat([pd.read_pickle('A.pkl'),pd.read_pickle('B.pkl')]).reset_index(drop=True); C=C[~C.project.isin(LAB)]
C['date']=pd.to_datetime(C.collection_date.where(C.collection_date.astype(str).str.match(r'^(19|20)\d\d')),format='mixed',errors='coerce',utc=True).dt.tz_localize(None)
D=C.sort_values('set').drop_duplicates('biosample'); D=D[D.pat.notna()&D.date.notna()]; T=pd.read_pickle('timing.pkl'); rows=[]
for n,p in zip(T.gene,T.patient):
    x=D[(D.pat==p)&D[n].isin([4,5])].sort_values('date'); rows+=[(n,p,a.acc,a.biosample,a.date.date(),bool(getattr(a,n)==4)) for a in x.itertuples()]
pd.DataFrame(rows,columns='gene patient accession biosample date contracted'.split()).to_csv('res/dates.csv',index=False)
W=pd.read_pickle('W.pkl'); W['mixed_state']=(W.contracted>0)&(W.intact>0); W.to_csv('res/patients.csv',index=False)
F=pd.read_pickle('F.pkl').sort_values('both',ascending=False,kind='stable'); F.to_csv('res/repeats_within_patients.csv',index=False); print(C.pat.nunique(),(C.groupby('pat').size()>1).sum(),len(F))
