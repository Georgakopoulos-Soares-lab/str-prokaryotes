import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.path[:0]=[STR_WORK+'/outcome/other_species',STR_WORK+'/outcome/isolates']; from nman import *; import glob
from scipy import stats,sparse; from scipy.sparse.csgraph import connected_components
src=open(STR_WORK+'/str-prokaryotes/analysis/35_further_pathogens_results.py').read(); a=src.index('def lineages'); b=src.index('def signflip'); exec(src[a:b])
z=np.load(glob.glob(STR_WORK+'/STR_prokaryotes_data/7_*/clinical/repeat_lengths_N_meningitidis.npz')[0]); acc=z['assembly'].astype(str); ix={x.split('.')[0][4:]:i for i,x in enumerate(acc)}; NB=z['neighbors']; site=z['site']; pr=pd.factorize(z['project'])[0]
d,K,X=load(STR_WORK+'/outcome/other_species/nmsel.pkl',STR_WORK+'/outcome/other_species/nmref.pkl',STR_WORK+'/outcome/other_species/nm_res.pkl'); pos=[ix.get(x.split('.')[0][4:],-1) for x in d.index]; print(sum(p>=0 for p in pos)); cty=np.full(len(acc),'?',dtype=object); 
for p,c in zip(pos,d.country):
    if p>=0: cty[p]=c
cs=pd.factorize(cty)[0]; case=(site=='invasive'); use=np.isin(site,['invasive','carriage']); r=[]
for i,k in enumerate(K):
    v=np.full(len(acc),np.nan)
    for p,x in zip(pos,d[f'on{i}']):
        if p>=0: v[p]=x
    if k['open']<300 or np.isfinite(v).sum()<300 or not .03<np.nanmean(v)<.97: continue
    for nm,ch in(('off',v==0),('on',v==1)):
        f=pairs(ch,np.isfinite(v)&~ch,case.astype(float),use,NB,cs); e=f.y-f.c
        if len(f)>=15: r.append((k['k'],k['gene'] or k['prod'][:25],nm,len(f),f.y.mean(),f.c.mean(),stats.ttest_1samp(e,0).pvalue,stats.wilcoxon(e[e!=0]).pvalue if (e!=0).sum()>5 else np.nan))
r=pd.DataFrame(r,columns='locus gene change lineages inv_changed inv_relatives p_t p_w'.split()).sort_values('p_t'); print(r.round(4).to_string())
r.to_csv(STR_WORK+'/outcome/other_species/near.csv',index=False)
i=4; v=np.full(len(acc),np.nan)
for p,x in zip(pos,d['on4']):
    if p>=0: v[p]=x
for nm,ch in(('off',v==0),('on',v==1)):
    for s,l in((cs,'country'),(pr,'project')):
        f=pairs(ch,np.isfinite(v)&~ch,case.astype(float),use,NB,s); e=(f.y-f.c); print(nm,l,len(f),round(f.y.mean(),3),round(f.c.mean(),3),'diff',round(e.mean(),3),'+-',round(1.96*e.std()/len(e)**.5,3),stats.ttest_1samp(e,0).pvalue)
q=d[d.on4.notna()]; print(pd.crosstab(q.g,q.on4), q.n4.eq(7).mean()); import json; sg=[json.loads(x).get('serogroup') or json.loads(x).get('serotype') for x in q.attr]; print(collections.Counter(map(str,sg)).most_common(8))
print(collections.Counter((g,int(n)) for g,n,o in zip(q.g,q.n4,q.on4) if o==0).most_common(12))
print('=====')
d['pp']=[z['project'][p] if p>=0 else '' for p in pos]; e=d[(d.pp!='')].copy(); e['g']=[z['site'][p] for p in pos if p>=0]; d2=e; d2['grp']=[f'{c}' if c>=0 else s for c,s in zip(d2.cc,d2.st)]
for i,n in((4,'siaD'),(38,'lgtG'),(43,'pilC'),(34,'lgtA'),(36,'nalP')):
    c=f'on{i}'; 
    for s in(['pp'],['pp','grp'],['country','grp'],['pp','country','grp']): print(n,s,[round(float(x),3) for x in test(d2,c,['invasive'],['carriage'],s)])
q=d2[d2.on4.notna()]; t=q.groupby(['pp','g']).on4.agg(['size','mean']).unstack().dropna(); print(t.round(2).to_string()); print(q.groupby(['country','pp','g']).size().unstack(fill_value=0).sort_values('carriage',ascending=False).head(20))
