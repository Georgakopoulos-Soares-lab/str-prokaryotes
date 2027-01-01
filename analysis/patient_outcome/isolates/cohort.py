import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import pandas as pd,json,re
d=pd.read_pickle(STR_WORK+'/outcome/isolates/all.pkl'); SP={'Klebsiella pneumoniae':'kp','Pseudomonas aeruginosa':'pa','Acinetobacter baumannii':'ab','Escherichia coli':'ec','Staphylococcus aureus':'sa'}
d['sp']=d.organism.map(lambda o:SP.get(' '.join(o.split()[:2]))); d=d[d.sp.notna()&(d.platform=='ILLUMINA')]
def g(j,*k):
    for q in k:
        v=j.get(q+'_sam',j.get(q)); 
        if v: 
            v=v[0] if isinstance(v,list) else v
            if v and not re.match(r'(?i)missing|not |n/?a$|unknown',str(v)): return str(v)
    return ''
R=[]
for t in d.itertuples():
    j=json.loads(t.jattr); o=g(j,'host_disease_outcome','outcome_30d').lower().strip()
    if not o: continue
    y=1 if re.match(r'(died|death|dead|die\b|deceased|fatal|expired|exitus)',o) and 'other cause' not in o else 0 if re.match(r'(discharged|discharge fully|discharge with|alive|improved|recover|cured?\b|clinical cure|survived|non-fatal|complicated|uncomplicated)',o) and 'prior' not in o else None
    h=(g(j,'host','host_scientific_name') or g(j,'specific_host')).lower(); R.append(dict(sp=t.sp,run=t.acc,biosample=t.biosample,project=t.bioproject,mbases=float(t.mbases or 0),outcome=o,death=y,host=h,patient=g(j,'host_subject_id'),source=g(j,'isolation_source','isolation_source_host_associated_s_dpl263').lower(),age=g(j,'host_age','host_description'),sex=g(j,'host_sex').lower(),date=g(j,'collection_date'),disease=g(j,'host_disease').lower(),geno=g(j,'genotype_ss_dpl92','mlst')))
r=pd.DataFrame(R); r=r[r.death.notna()&(r.host.str.contains('sapiens|human')|(r.host==''))].sort_values(['sp','mbases'],ascending=[True,False]).drop_duplicates('biosample'); r['death']=r.death.astype(int)
n0=len(r); r=r.sort_values(['date','run']); r['pid']=[p+'|'+(q or b) for p,q,b in zip(r.project,r.patient,r.biosample)]; r['first']=~r.duplicated(['sp','pid']); r.to_csv(STR_WORK+'/outcome/isolates/cohort.csv',index=False)
print(n0,'isolates',r['first'].sum(),'patients'); q=r[r['first']]; print(q.groupby(['sp','project']).death.agg(['size','sum']).query('size>=10').to_string()); print(q.groupby('sp').death.agg(['size','sum'])); print(q[q['project']=='PRJNA1127607'].source.value_counts().head(25))
