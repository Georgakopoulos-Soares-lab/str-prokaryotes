import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.path[:0]=[STR_WORK+'/outcome/other_species',STR_WORK+'/outcome/isolates']; from nman import *; import json; from scipy.stats import norm; O=STR_WORK+'/str-prokaryotes/figures/inputs/'
U=pd.read_pickle('U2.pkl'); G=pd.read_csv(O+'oipA_by_diagnosis.csv').set_index('assembly'); st=lambda v:'not read' if pd.isna(v) else 'on' if v else 'off'
q=pd.DataFrame(dict(bioproject=U.proj,country=U.country,diagnosis=U.g.replace({'control':'no disease'}),cagA=np.where(U.cag,'present','absent')),index=U.index); q.index.name='assembly'
rep=pickle.load(open('sab.pkl','rb'))
for n,k,s,o in(('sabA','HP0725','sabA','Aon'),('sabB','HP0722','sabB','Bon')):
    a=U[s].astype(float); b=U[o].astype(float); v=a.where(a.notna(),b); q[n]=[st(x) for x in v]; q[n+'_by_sequence']=[st(x) for x in a]; q[n+'_by_place']=[st(x) for x in b]
    q[n+'_CT_copies']=[max([x['rep'] for x in rep[i].get(k,[])]+[0]) or (int(U[o[0]+'rep'][i]) if pd.notna(U[o[0]+'rep'][i]) else None) for i in U.index]
q.reset_index().to_csv(O+'sabA_sabB_by_diagnosis.csv',index=False)
R=[]
for n in('sabA','sabB'):
  for how in('','_by_sequence','_by_place'):
    for nm,c in(('ulcer or cancer',['ulcer','cancer']),('ulcer',['ulcer']),('cancer',['cancer'])):
      z=q[(q[n+how]!='not read')&q.diagnosis.isin(c+['gastritis','no disease'])].copy(); z['g']=z.diagnosis; z['on']=(z[n+how]=='on').astype(float)
      for m,s in(('within study',['bioproject']),('within study and cagA status',['bioproject','cagA']),('within country',['country'])):
        r=test(z,'on',c,['gastritis','no disease'],s); R.append((n,{'':'by sequence, or by place if not found','_by_sequence':'by sequence only','_by_place':'by place only'}[how],nm,m,*r))
R=pd.DataFrame(R,columns='gene copy_found_by diagnosis model on_in_cases n_cases on_in_controls n_controls OR low high n_informative p'.split()); R.to_csv('sab_or.csv',index=False); print(R[R.model!='within country'].round(4).to_string())
# correction over the 14 switching genes of H. pylori
o=pd.read_csv(STR_WORK+'/outcome/h_pylori/phase_res.csv'); print(o.columns.tolist())
for c in('cancer','ulcer','ulcer or cancer'):
    p=o[o.case==c].set_index('gene').p if 'gene' in o else None; p=pd.concat([p,R[(R.diagnosis==c)&(R.model=='within study')&(R.copy_found_by.str.startswith('by sequence, or'))].set_index('gene').p]).sort_values(); m=len(p); print(c,m,pd.DataFrame(dict(p=p,q=(p*m/np.arange(1,m+1))[::-1].cummin()[::-1])).head(4))
# meningococcus
d,K,X=load('nmsel.pkl','nmref.pkl','nm_res.pkl'); d['yr']=pd.to_numeric(d.yr,errors='coerce'); d['grp']=[f'group {c+1}' if c>=0 else 'type '+__import__('hashlib').md5(s.encode()).hexdigest()[:6] for c,s in zip(d.cc,d.st)]; d['type']=[__import__('hashlib').md5(s.encode()).hexdigest()[:8] for s in d.st]
u=pd.read_pickle('nm_u.pkl'); d['used']=np.where(d.index.isin(u.index),'yes','no')
N={4:'siaD',36:'nalP',38:'lgtG',34:'lgtA',9:'pglA',17:'pglE',31:'pglI',29:'hmbR',41:'hpuA',21:'NMB1255',32:'pilC1',43:'pilC (NMA0609)',26:'autB',53:'modA-like (NMA1467)',64:'modB-like (NMC1310)',22:'modA-like (NMB1375)',28:'opa (NMB1636)',56:'opa (NMA1676)',44:'pglH',45:'pglH-like (NMA0641)',67:'tbp-like (NMC1946)'}
t=[]
for i,k in enumerate(K):
    c=f'on{i}'; o=d[c].dropna()
    if i==3 or k['open']<300 or len(o)<.05*len(d) or not .03<o.mean()<.97: continue   # NMB_RS11990 is the start of pilC in another frame
    row=[N.get(i,k['gene'] or k['k']),{'NMB_RS11835':'NMB2032'}.get(k['k'],k['k']),k['prod'] or '',k['tract'][:12],k['p']]
    a=test(d[d.used=='yes'],c,['invasive'],['carriage'],['country','grp']); b=test(d,c,['invasive'],['carriage'],['country','grp']); us=test(d[d.country=='USA'],c,['invasive'],['carriage'],['country','grp']); nu=test(d[d.country!='USA'],c,['invasive'],['carriage'],['country','grp']); t.append(row+a+[b[4],b[5],b[6],b[8],us[4],us[5],us[6],nu[4],nu[5],nu[6]])
t=pd.DataFrame(t,columns='gene locus product tract tract_starts_at on_in_invasive n_invasive on_in_carriage n_carriage OR low high n_informative p OR_all_genomes low_all high_all p_all OR_USA low_USA high_USA OR_other_countries low_other high_other'.split()); s=t.p.dropna().sort_values(); m=len(s); t.insert(14,'q',(s*m/np.arange(1,m+1))[::-1].cummin()[::-1]); t=t.sort_values('p'); t.to_csv(STR_WORK+'/str-prokaryotes/figures/inputs/meningococcus_switch_tests.csv',index=False); print(t.round(4).to_string())
e=pd.DataFrame(dict(bioproject=d.proj,country=d.country,year=d.yr,isolate_from=d.g,sequence_type=d.type,strain_family=d.grp,used=d.used),index=d.index); e.index.name='assembly'
for i in(4,38,36,34,32,29): e[N[i]]=[st(v) for v in d[f'on{i}']]; e[N[i]+'_tract']=d[f'n{i}'].where(d[f'on{i}'].notna())
e.reset_index().to_csv(O+'meningococcus_genomes.csv',index=False)
# H. influenzae and Campylobacter
def neg(sel,ref,out,comps,src):
    d,K,X=load(sel,ref,out); d['grp']=[f'{c}' if c>=0 else s for c,s in zip(d.cc,d.st)]; d['src']=src(d); T=[]
    for nm,c,ct in comps:
        r=scan(d,K,c,ct,['src','grp']); r.insert(0,'compared',nm); r['product']=[K[i]['prod'] for i in r.i]; m=r.p.notna().sum(); s=r.p.dropna().sort_values(); r['q']=(s*m/np.arange(1,m+1))[::-1].cummin()[::-1]; T.append(r)
    return d,pd.concat(T).drop(columns='i').rename(columns=dict(on1='on_in_cases',n1='n_cases',on0='on_in_controls',n0='n_controls',lo='low',hi='high',ninf='n_informative'))
h,a=neg('hisel.pkl','hiref.pkl','hi_res.pkl',[('ear infection v carriage',['otitis'],['carriage']),('invasive disease v carriage',['invasive'],['carriage']),('chronic lung disease v carriage',['copd'],['carriage'])],lambda d:np.where(d.proj.isin(['PRJNA450095','PRJNA786653']),d.proj,d.country)); c,b=neg('cjsel2.pkl','cjref.pkl','cj_res.pkl',[('Guillain-Barre syndrome v enteritis',['GBS'],['enteritis'])],lambda d:d.country)
a.insert(0,'species','H. influenzae'); b.insert(0,'species','C. jejuni'); b=b[~b.locus.str.contains('xx')]; T=pd.concat([a,b]); T['gene']=[g if g!=l else '' for g,l in zip(T.gene,T.locus)]; T.to_csv('neg_tests.csv',index=False); print(T.groupby(['species','compared']).agg(n=('q','size'),q=('q','min'))); print(h.g.value_counts().to_dict(),c.g.value_counts().to_dict())
L=pd.concat([pd.DataFrame(dict(species=n,bioproject=x.proj,country=x.country,isolate_from=x.g.replace({'otitis':'ear infection','copd':'chronic lung disease','eye':'eye infection','GBS':'Guillain-Barre syndrome'}))) for n,x in(('H. influenzae',h),('C. jejuni',c))]); L.index.name='assembly'; L.reset_index().to_csv('neg_genomes.csv',index=False)
