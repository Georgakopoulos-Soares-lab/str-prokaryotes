import pickle,pandas as pd,re
D=pd.DataFrame(pickle.load(open('R.pkl','rb'))); h=(D['@host_disease'].fillna('')+' | '+D.get('@gastrointest_disord',pd.Series('',D.index)).fillna('')+' | '+D.get('@disease',pd.Series('',D.index)).fillna('')).str.lower()
def f(s,d):
    if re.search('malt|lymphoma|screen',s): return ''
    if re.search('control',str(d).lower()) and 'cancer' in str(d).lower(): return 'control'
    if re.search('this is a cancer case',str(d).lower()): return 'cancer'
    if re.search('cancer|carcinoma|tumou?r|neoplas',s) and not re.search('non-?cancer|no cancer|family',s): return 'cancer'
    if re.search(r'ulcer|\bpud\b|\bdu\b|\bgu\b',s) and not re.search('non-?ulcer|without',s): return 'ulcer'
    if re.search('metaplas|dysplas',s): return 'metaplasia'
    if re.search('gastritis|non-?ulcer dyspepsia|functional dyspepsia|\\bnag\\b',s): return 'gastritis'
    return ''
D['g']=[f(a,b) for a,b in zip(h,D['@host_description'])]; D=D[D.g!=''].drop_duplicates('bs'); print(D.g.value_counts()); t=pd.crosstab(D.proj,D.g); print(t[(t.sum(1)>9)].to_string()); print(D.level.value_counts()); D[['acc','proj','bs','strain','g','n','level','@host_disease','@geo_loc_name','@host_description']].to_csv('coh.csv',index=False)
print(D.groupby('g')['@host_disease'].agg(lambda v:v.value_counts().head(12).to_dict()).to_dict())
