import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import json,glob,re,pandas as pd
O={'37':'Cured','26':'Failed','29':'Died','19':'Failed','22':'Failed','27':'Failed','38':'Failed','04':'Died','09':'Died','10':'Died','12':'Died','14':'Died','18':'Died','21':'Died','25':'Died','36':'Died','39':'Died','28':'LTFU','40':'NE','03':'Died','33':'Died','35':'Died','31':'Cured','06':'Completed','15':'Completed','02':'Died','05':'Died','32':'Died','11':'LTFU','24':'LTFU','17':'NE','20':'Cured','30':'Cured','08':'Completed','16':'Completed','01':'Died','07':'Died','23':'Died','34':'LTFU','13':'NE'}
import collections; print(len(O),collections.Counter(O.values()))
x=pd.read_excel(STR_WORK+'/outcome/tuberculosis/NIHMS1948538-supplement-2.xlsx',sheet_name=0); x.columns=['p','ers','fu','dst','date','grp','cov','m','days','dist','int','clus','lin']
x=x[x.ers.astype(str).str.startswith('ERS')].copy(); x['n']=x.ers.str[3:].astype(int)
R=[json.load(open(f)) for f in glob.glob(STR_WORK+'/outcome/tuberculosis/o/ERR*.json')]; r=pd.DataFrame(R); r['s']=r.name.str[5:].astype(int); print(len(x),len(r)); print(x.n.min(),x.n.max(),r.s.min(),r.s.max())
off=r.s.min()-x.n.min()
D={a:b for a,b in zip(r.s-off,r.v)}; Cc=dict(zip(r.s-off,r['cov']))
for p,g in x.groupby('p'):
    print(p,O[p[:2]],g.grp.iloc[0])
    for _,q in g.sort_values('fu').iterrows(): print('   ',q.fu,Cc.get(q.n),[(a,b,f) for a,b,c,f in D.get(q.n,[]) if (b[0]!='*' and f>=.05 or f>.2) and a!=-10])
