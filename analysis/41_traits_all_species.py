"""Genome size, growth temperature and gene classes against the number of arrays and the units per array, over all species (Fig. 1d,e).
python 41_traits_all_species.py <7_Intermediate_files/gene_screen> <output folder>
Phylogenetic regression with GC content, its square and the type of assembly as covariates; the larger of the ordinary and the clade-robust error."""
import os,sys,gzip,shutil,subprocess,numpy as np,pandas as pd
from scipy import stats,sparse
HERE=os.path.dirname(os.path.abspath(__file__)); IN,OUTD=sys.argv[1:3]; os.makedirs(OUTD,exist_ok=True); CODE=os.path.join(HERE,'..')
for f in ('bac.tree','ar.tree'):
    if not os.path.exists(f'{CODE}/{f}'):
        with gzip.open(f'{IN}/{f}.gz') as a,open(f'{CODE}/{f}','wb') as b: shutil.copyfileobj(a,b)
if not os.path.exists(CODE+'/src/pic2.so'): subprocess.run(['make','-C',CODE,'src/pic2.so'],check=True)
sys.path.insert(0,CODE+'/src'); import strlib as SL
A=pd.read_csv(IN+'/traits.csv.gz'); D=pd.read_csv(IN+'/species.csv.gz'); F=pd.read_csv(IN+'/families.csv.gz'); X=sparse.load_npz(IN+'/presence.npz').tocsc(); SL.ordlab=A.set_index('tip')[['order','class','phylum']]
zs=lambda v:(v-np.nanmean(v))/np.nanstd(v); D['assembly_type']=np.where(D.draft==1,'draft','complete')
def base(d): g=zs(d.gcf.values); return [g,g**2]+[(d.assembly_type==l).values.astype(float) for l in ('draft','MAG') if 0<(d.assembly_type==l).sum()<len(d)]
def fit(d,cols,y,k): r=SL.gls(SL.Tree(list(d.tip)),np.asarray(y,float),np.column_stack(cols),list(d.tip)); return np.asarray(r['b']),np.maximum(r['se'],r['cr'])[:k],r['lam']
out=[]
def add(name,d,x,extra=[]): b,s,l=fit(d,[x]+extra+base(d),d.y_arrays,1); out.append((name,len(d),2**b[0],2**(b[0]-1.96*s[0]),2**(b[0]+1.96*s[0]),b[0],s[0],l)); print(name,len(d),'%.3f (%.3f-%.3f)'%out[-1][2:5],flush=True)
size=lambda d:np.log2(d.bp.values); T=A[A.growth_temperature.notna()]
for nm,d in [('all species',A)]+[(k,A[A.assembly_type==k]) for k in ('complete','draft','MAG')]: add('doubling of genome size, '+nm,d,size(d))
for nm,d in [('all species',T)]+[(k,T[T.assembly_type==k]) for k in ('complete','draft','MAG')]+[('below 45 C',T[T.growth_temperature<45])]: add('10 C, '+nm,d,d.growth_temperature.values/10,[size(d)])
pd.DataFrame(out,columns='model species fold low high log2_effect se lambda'.split()).to_csv(OUTD+'/size_and_temperature.csv',index=False)
# residuals by temperature, intervals from resampling orders
C=np.column_stack([size(T)]+base(T)); b,_,_=fit(T,[C],T.y_arrays,1); e=T.y_arrays.values-C@b[:C.shape[1]]; q=T.assign(e=e-np.median(e)); rg=np.random.default_rng(0); R=[]
for k,x in q.groupby(pd.cut(q.growth_temperature,(0,15,22,27,32,37.5,42,50,60,75,110)),observed=True):
    o=x.groupby('order').e.agg(['sum','size']).values; bs=[(lambda w:w[:,0].sum()/w[:,1].sum())(o[rg.integers(0,len(o),len(o))]) for _ in range(1000)]; R.append((x.growth_temperature.mean(),2**x.e.mean(),*2**np.percentile(bs,[2.5,97.5]),len(x)))
pd.DataFrame(R,columns='mean_temperature arrays_relative_to_expected low high species'.split()).to_csv(OUTD+'/temperature_bins.csv',index=False)
# gene classes and genome size together, in standard deviations
CL=['Toxin-antitoxin','Restriction-modification','Transposase, integrase','Phage']; N=np.column_stack([np.asarray((X[:,np.flatnonzero(F.gene_class==c)]>0).sum(1)).ravel() for c in CL]).astype(float); P=[]
for outcome,y in (('Number of arrays','y_arrays'),('Units per array','y_long_arrays')):
    m=np.isfinite(D[y].values); d=D[m]; v=d[y].values; b,s,l=fit(d,[zs(np.log2(1+N[m][:,j])) for j in range(4)]+[zs(size(d))]+base(d),v,5); P+=[(outcome,p,b[i]/v.std(),s[i]/v.std(),len(d)) for i,p in enumerate(CL+['Genome size'])]
    t=np.isfinite(d.growth_temperature.values); d=d[t]; v=v[t]; b,s,l=fit(d,[zs(d.growth_temperature.values),size(d)]+base(d),v,1); P.append((outcome,'Growth temperature',b[0]/v.std(),s[0]/v.std(),len(d)))
P=pd.DataFrame(P,columns='outcome predictor effect_sd se_sd species'.split()); P['p']=2*stats.norm.sf(abs(P.effect_sd/P.se_sd)); P.to_csv(OUTD+'/predictors.csv',index=False); print(P.round(4).to_string())
