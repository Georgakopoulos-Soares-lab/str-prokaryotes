"""Which genes and functions gain or lose repeat units within species, from recent changes in eight pathogens.
python 40_genes_that_gain_and_lose_units.py <7_Intermediate_files/clinical> <output folder>
Reads recent_changes.csv.gz (39_recent_changes.py) and product_groups.csv.gz (protein names in KEGG and Gene Ontology groups).
Expected numbers: rate of loss (gain) of repeats of the same type and number of units, times the activity of the species.
A change shifts the reading frame if its net length is not a multiple of three bases, whatever the length of the unit.
Writes rates_by_units.csv, functions.csv, frame_contrast.csv, repeats.csv.gz and genes.csv.gz."""
import os,sys,numpy as np,pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','src')); import genecls
IN,OUTD=sys.argv[1:3]; os.makedirs(OUTD,exist_ok=True); CAP=20
def bh(p): p=np.asarray(p,float); o=np.argsort(p); q=np.empty(len(p)); q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; return np.minimum(q,1)
g=pd.read_csv(IN+'/recent_changes.csv.gz',keep_default_na=False,na_values=['nan','']); g=g[g.tag.notna()].copy(); g['product']=g['product'].fillna('hypothetical protein').str.replace('%2C',',')
g['type']=np.where(g.k==1,np.where(g.unit.isin(['G','C']),'G/C','A/T'),np.where(g.k<=4,g.k.astype(str)+' bp','5-9 bp')); g['n']=np.minimum(g.units.round().astype(int),np.where(g.k==1,np.where(g.type=='G/C',10,11),np.where(g.k<=4,9,5)))
g=g[g.n>=g.type.map({'A/T':5,'G/C':5,'2 bp':4,'3 bp':3,'4 bp':3,'5-9 bp':3})].reset_index(drop=True)   # shorter ancestral lengths were not scanned
def expected(c):
    """rates by type and units, and one factor per species, fitted in turn; counts of one repeat are capped so that no single repeat sets a rate"""
    y=np.minimum(g[c],CAP); r=pd.Series(1.,index=g.species.unique()); s=[g.type,g.n]; m=pd.MultiIndex.from_arrays(s)
    for _ in range(30): w=g.opp*g.species.map(r).values; base=(y.groupby(s).sum()/w.groupby(s).sum()).reindex(m).values; r=y.groupby(g.species).sum()/pd.Series(g.opp.values*base,index=g.index).groupby(g.species).sum()
    return y.astype(float),g.opp.values*base*g.species.map(r).values.astype(float)
g['loss_keep'],g['gain_keep']=g.loss-g.loss_shift,g.gain-g.gain_shift
for a_,b_ in (('shift','S'),('keep','K')): g['L'+b_],g['EL'+b_]=expected('loss_'+a_); g['G'+b_],g['EG'+b_]=expected('gain_'+a_)
g['L'],g['EL']=expected('loss'); g['G'],g['EG']=expected('gain'); g['cls']=g['product'].map({p:genecls.cls(p) for p in g['product'].unique()}); print('changes',int(g.loss.sum()+g.gain.sum()),'shifting',int(g.loss_shift.sum()+g.gain_shift.sum()),'after the cap',int(g[['L','G']].values.sum()))
print('repeats',g.groupby(['species','start']).ngroups,'genes',g.groupby(['species','tag']).ngroups,'losses',g.loss.sum(),'gains',g.gain.sum()); rng=np.random.default_rng(5)
# rates by number of units, intervals from resampling genes
R=[]
for (ty,n),x in g.groupby(['type','n']):
    if x.loss.sum()+x.gain.sum()<100 or x.start.nunique()<10: continue
    v=x.groupby(['species','tag'])[['loss','gain','opp']].sum().values.astype(float); b=rng.poisson(1,(1000,len(v)))@v; b=b[(b[:,2]>0)&(b[:,0]+b[:,1]>0)]; o=v.sum(0); pc=lambda z:np.percentile(z,[2.5,97.5]); R.append((ty,n,x.groupby(['species','start']).ngroups,o[2],o[0],o[1],o[0]/o[2]*1e4,*pc(b[:,0]/b[:,2]*1e4),o[1]/o[2]*1e4,*pc(b[:,1]/b[:,2]*1e4),o[1]/(o[0]+o[1]),*pc(b[:,1]/(b[:,0]+b[:,1]))))
pd.DataFrame(R,columns='repeat_type units repeats genomes_compared losses gains losses_per_10000 losses_low losses_high gains_per_10000 gains_low gains_high share_of_gains share_low share_high'.split()).to_csv(OUTD+'/rates_by_units.csv',index=False)
# functions: observed over expected changes, intervals and p-values from resampling genes
u=g.groupby(['species','tag']).agg(gene=('gene','first'),product=('product','first'),cls=('cls','first'),L=('L','sum'),G=('G','sum'),EL=('EL','sum'),EG=('EG','sum'),losses=('loss','sum'),gains=('gain','sum'),repeats=('start','nunique')).reset_index(); W=rng.poisson(1,(2000,len(u))).astype(np.float32)
fr={f:g.groupby(['species','tag'])[['L'+s,'G'+s,'EL'+s,'EG'+s]].sum().reindex(pd.MultiIndex.from_frame(u[['species','tag']])).fillna(0).values.astype(np.float32) for f,s in (('in frame','K'),('frame shift','S'))}; ALL=u[['L','G','EL','EG']].values.astype(np.float32)
def test(m,V=ALL):
    i=np.flatnonzero(m); v=V[i]; o=v.sum(0); b=W[:,i]@v; f=lambda q:np.stack([np.log((q[...,0]+.5)/(q[...,2]+.5)),np.log((q[...,1]+.5)/(q[...,3]+.5)),np.log((q[...,0]+q[...,1]+.5)/(q[...,2]+q[...,3]+.5))],-1); r=f(o); rb=f(b); se=rb.std(0); d=r[1]-r[0]; sd=(rb[:,1]-rb[:,0]).std(); s=u.iloc[i].assign(o=v[:,0]+v[:,1],e=v[:,2]+v[:,3]).groupby('species')[['o','e']].sum(); s=s[s.e>=5]; P=lambda x,q:2*stats.norm.sf(abs(x/q))
    return dict(genes=len(i),species=u.species.iloc[i].nunique(),losses=o[0],gains=o[1],expected_losses=o[2],expected_gains=o[3],ratio=np.exp(r[2]),ratio_low=np.exp(r[2]-1.96*se[2]),ratio_high=np.exp(r[2]+1.96*se[2]),ratio_losses=np.exp(r[0]),ratio_gains=np.exp(r[1]),balance=np.exp(d),balance_low=np.exp(d-1.96*sd),balance_high=np.exp(d+1.96*sd),p=P(r[2],se[2]),p_balance=P(d,sd),species_above_1=int((s.o>s.e).sum()),species_compared=len(s))
rows=[dict(source='Gene class',name=c,repeats='all',**test((u.cls==c).values)) for c in sorted(u.cls.unique())]+[dict(source='Gene class',name=c,repeats=f,**test((u.cls==c).values,fr[f])) for f in fr for c in sorted(u.cls.unique())]
CON=['Translation','Replication, repair, recombination','RNA synthesis and decay','Cell wall, division','Metabolic enzymes']; con=u.cls.isin(CON).values; unk=(u.cls=='Hypothetical or uncharacterized').values
for nm,m in (('Conserved functions',con),('Unknown function',unk),('Other functions',~con&~unk)): rows+=[dict(source='Three groups',name=nm,repeats=f,**test(m,V)) for f,V in [('all',ALL),*fr.items()]]
# frameshifting against frame-preserving changes in the same genes: ratio of the two observed/expected ratios, from resampling genes and species
lr=lambda v:np.log((v[...,0]+v[...,1]+.5)/(v[...,2]+v[...,3]+.5)); FC=[]; sp=u.species.values; SP=np.unique(sp)
for nm,m in (('Conserved functions',con),('Unknown function',unk),('Other functions',~con&~unk)):
    i=np.flatnonzero(m); a,b=fr['frame shift'][i],fr['in frame'][i]; d0=lr(a.sum(0))-lr(b.sum(0)); d=lr(W[:,i]@a)-lr(W[:,i]@b); sa,sb=[np.array([v[sp[i]==s].sum(0) for s in SP]) for v in (a,b)]; w=np.array([np.bincount(rng.integers(0,len(SP),len(SP)),minlength=len(SP)) for _ in range(2000)]); e=lr(w@sa)-lr(w@sb); pc=lambda v:np.exp(np.percentile(v,[2.5,97.5])); FC.append((nm,len(i),np.exp(d0),*pc(d),2*stats.norm.sf(abs(d0/d.std())),*pc(e)))
FC=pd.DataFrame(FC,columns='genes_with number_of_genes shift_over_keep low_genes high_genes p_genes low_species high_species'.split()); FC.to_csv(OUTD+'/frame_contrast.csv',index=False); print(FC.to_string())
S=pd.read_csv(IN+'/product_groups.csv.gz'); S=S[S['product'].isin(set(u['product']))]
for (a,b),x in S.groupby(['source','name']):
    m=u['product'].isin(set(x['product'])).values
    if m.sum()>=20 and u.species[m].nunique()>=4 and ALL[m][:,2:].sum()>=40: rows.append(dict(source=a,name=b,repeats='all',**test(m)))
T=pd.DataFrame(rows)
for c in ('p','p_balance'): T[c.replace('p','q',1)]=T.groupby(['source','repeats'])[c].transform(bh)
T.to_csv(OUTD+'/functions.csv',index=False)
# single repeats: more losses or gains than expected (negative binomial), and direction (binomial against the expected split)
lm=g.sort_values('opp').groupby(['species','start']).units.last(); r=g.groupby(['species','start']).agg(unit_bp=('k','first'),unit=('unit','first'),repeat_type=('type','first'),gene=('gene','first'),tag=('tag','first'),product=('product','first'),gene_class=('cls','first'),position_in_gene=('rel','first'),losses=('loss','sum'),gains=('gain','sum'),expected_losses=('EL','sum'),expected_gains=('EG','sum')).reset_index(); r.insert(4,'usual_units',lm.reindex(pd.MultiIndex.from_frame(r[['species','start']])).values)
for c,e in (('losses','expected_losses'),('gains','expected_gains')):
    m=r[e].clip(1e-3); k=np.exp(minimize_scalar(lambda z:-stats.nbinom.logpmf(np.minimum(r[c],200),np.exp(z),np.exp(z)/(np.exp(z)+m)).sum(),bounds=(-6,4),method='bounded').x); r['q_'+c]=bh(stats.nbinom.sf(r[c]-1,k,k/(k+m))); print(c,'dispersion',round(k,3),'repeats above expectation',(r['q_'+c]<.05).sum())
s=(r.losses+r.gains)>=8; p0=(r.expected_gains/(r.expected_gains+r.expected_losses)).clip(.02,.98); r['q_direction']=np.nan; r.loc[s,'q_direction']=bh([stats.binomtest(int(a),int(a+b),p).pvalue for a,b,p in zip(r.gains[s],r.losses[s],p0[s])]); r['direction']=np.where(r.q_direction<.05,np.where(r.gains/(r.gains+r.losses).clip(lower=1)>p0,'expansion','contraction'),''); print('tested for direction',s.sum(),r.direction.value_counts().to_dict())
print('either',((r.q_losses<.05)|(r.q_gains<.05)).sum(),'unchanged',round(((r.losses+r.gains)==0).mean(),3),'top 1% hold',round((r.losses+r.gains).sort_values(ascending=False).head(len(r)//100).sum()/(r.losses+r.gains).sum(),3))
r.sort_values(['losses','gains'],ascending=False).to_csv(OUTD+'/repeats.csv.gz',index=False); u.drop(columns=['L','G']).rename(columns=dict(cls='gene_class',EL='expected_losses',EG='expected_gains')).sort_values('losses',ascending=False).to_csv(OUTD+'/genes.csv.gz',index=False)
