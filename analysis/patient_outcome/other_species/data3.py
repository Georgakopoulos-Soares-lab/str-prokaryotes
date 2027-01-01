import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.argv=['x']; exec(open(STR_WORK+'/outcome/other_species/near.py').read().split("r=[]")[0])
T=pd.read_csv(STR_WORK+'/str-prokaryotes/figures/inputs/meningococcus_switch_tests.csv'); d['pp']=[z['project'][p] if p>=0 else '' for p in pos]; e=d[d.pp!=''].copy(); e['g']=[z['site'][p] for p in pos if p>=0]; e['grp']=[f'{c}' if c>=0 else s for c,s in zip(e.cc,e.st)]
key={('NMB2032' if k['k']=='NMB_RS11835' else k['k']):i for i,k in enumerate(K) if k['open']>=300}; r=[]
for g,l,pr_ in zip(T.gene,T.locus,T['product']):
    i=4 if l=='NMB0067' else key[l]; c=f'on{i}'; a=test(e,c,['invasive'],['carriage'],['pp']); b=test(e,c,['invasive'],['carriage'],['pp','grp']); x=test(e,c,['invasive'],['carriage'],['country','grp']); r.append([g if g!=l else '',l,pr_,K[i]['tract'][:12],*a,*b[4:],*x[4:7],x[8]])
r=pd.DataFrame(r,columns='gene locus product tract on_in_invasive n_invasive on_in_carriage n_carriage OR low high n_informative p OR_family low_family high_family n_informative_family p_family OR_country low_country high_country p_country'.split()); r['product']=r['product'].str.replace('%2C',',').str.replace('%27',"'")
for p,q in(('p','q'),('p_family','q_family')):
    s=r[p].dropna().sort_values(); m=len(s); r[q]=(s*m/np.arange(1,m+1))[::-1].cummin()[::-1]
r=r.sort_values('p_family'); r.to_csv('nm_tests.csv',index=False); print(r.drop(columns=['product','tract']).round(3).to_string()); print(len(e),e.g.value_counts().to_dict())
g=e[['pp','country','g']].rename(columns=dict(pp='bioproject',g='isolate_from')); g.insert(0,'species','N. meningitidis')
for i,n in((4,'siaD'),(38,'lgtG'),(29,'hmbR'),(36,'nalP')): g[n]=['not read' if pd.isna(v) else 'on' if v else 'off' for v in e[f'on{i}']]
g.index.name='assembly'; g.reset_index().to_csv('nm_genomes.csv',index=False)
