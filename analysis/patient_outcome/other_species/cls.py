import pandas as pd,json,re,sys
def lab(a):
    t=' | '.join(str(a.get(k,'')) for k in('isolation_source','host_disease','host_health_state','host_disease_stage','isolation source','disease','host_status','sample_type','source_type','clinical_information','phenotype','isolate')).lower()
    inv=re.search(r'blood|csf|cerebrospinal|invasive|sterile|mening(?:itis|ococ\w* (?:dis|inf|sep))|septic|sepsis|bacter[ae]*mia|\bimd\b|joint|synovial',t) and not re.search('non-?invasive',t)
    car=re.search(r'carri|healthy|asymptomatic|nasophar|oropharyn|throat|pharyn',t)
    dis=re.search(r'invasive|meningitis|disease|infection|sepsis|bacter',str(a.get('host_disease','')).lower())
    ca=re.search(r'carri|healthy|asymptomatic|not collected|missing|^$|not applic|none',str(a.get('host_disease','')).lower())
    sp=dict(inv=bool(inv),car=bool(car and ca and not (inv)))
    if re.search(r'copd|chronic obstr',t): return 'copd'
    if 'otitis' in t: return 'otitis'
    if re.search('conjunct|eye',t): return 'eye'
    return 'invasive' if sp['inv'] else 'carriage' if sp['car'] else ''
if __name__=='__main__':
  for f in sys.argv[1:]:
    d=pd.read_csv(f); d['g']=[lab(json.loads(x)) for x in d.attr]; print(f,d.g.value_counts().to_dict()); c=pd.crosstab(d.proj,d.g); 
    c=c[(c.get('carriage',0)>=5)&(c.drop(columns=['','carriage'],errors='ignore').sum(axis=1)>=5)]; print(c.sum().to_dict()); print(c.sort_values('carriage',ascending=False).head(25).to_string()); d.to_pickle(f.replace('.csv','.pkl'))
    p=c.index[:0]
    for p in c.sort_values('carriage',ascending=False).index[:5]:
        for x in ('invasive','carriage'):
            z=d[(d.proj==p)&(d.g==x)]; 
            if len(z): print(p,x,z.attr.iloc[0][:400])
