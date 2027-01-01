"""Checks of the comparative models: treatment of species without STR loci, minimum number of loci, the two insertion families in subsets of species,
and the associated gene families in complete and in draft genomes.
python 51_sensitivity_of_the_comparative_models.py <7_Intermediate_files/gene_screen> <output folder> [<output folder of 37>]
Phylogenetic regression with GC content, its square and the type of assembly as covariates; the larger of the ordinary and the clade-robust error."""
import os,sys,gzip,shutil,subprocess,numpy as np,pandas as pd
from scipy import stats,sparse
HERE=os.path.dirname(os.path.abspath(__file__)); IN,OUTD=sys.argv[1:3]; G37=sys.argv[3] if len(sys.argv)>3 else IN+'/results'; os.makedirs(OUTD,exist_ok=True); CODE=os.path.join(HERE,'..')
for f in ('bac.tree','ar.tree'):
    if not os.path.exists(f'{CODE}/{f}'):
        with gzip.open(f'{IN}/{f}.gz') as a,open(f'{CODE}/{f}','wb') as b: shutil.copyfileobj(a,b)
if not os.path.exists(CODE+'/src/pic2.so'): subprocess.run(['make','-C',CODE,'src/pic2.so'],check=True)
sys.path.insert(0,CODE+'/src'); import strlib as SL
A=pd.read_csv(IN+'/traits.csv.gz'); D=pd.read_csv(IN+'/species.csv.gz'); F=pd.read_csv(IN+'/families.csv.gz'); X=sparse.load_npz(IN+'/presence.npz').tocsc(); SL.ordlab=A.set_index('tip')[['order','class','phylum']]
zs=lambda v:(v-np.nanmean(v))/np.nanstd(v); D['assembly_type']=np.where(D.draft==1,'draft','complete'); size=lambda d:np.log2(d.bp.values)
def base(d): g=zs(d.gcf.values); return [g,g**2]+[(d.assembly_type==l).values.astype(float) for l in ('draft','MAG') if 0<(d.assembly_type==l).sum()<len(d)]
def fit(d,cols,y,k,lam=None): r=SL.gls(SL.Tree(list(d.tip)),np.asarray(y,float),np.column_stack(cols),list(d.tip),lam); return np.asarray(r['b'])[:k],np.maximum(r['se'],r['cr'])[:k],r['lam']
ci=lambda b,s:(2**b,2**(b-1.96*s),2**(b+1.96*s))
def zeros():
    v=2**A.y_arrays.values-.5; T=A.growth_temperature.notna().values; pos=v>.25; R=[]   # number of loci, corrected for the type of assembly
    for nm,m,y in [(f'log2 of the number plus {c}',np.ones(len(A),bool),np.log2(np.maximum(v,0)+c)) for c in (.25,.5,1,2)]+[('species with at least one locus',pos,np.log2(np.maximum(v,.5))),('presence of any locus (difference in share)',np.ones(len(A),bool),pos.astype(float))]:
        lin='presence' in nm
        for pr,w in (('doubling of genome size',m),('10 °C of growth temperature',m&T)):
            d=A[w]; x=[size(d)] if pr[0]=='d' else [d.growth_temperature.values/10,size(d)]; b,s,l=fit(d,x+base(d),y[w],1); e=(b[0],b[0]-1.96*s[0],b[0]+1.96*s[0]) if lin else ci(b[0],s[0]); R.append((nm,pr,len(d),*e,l)); print(R[-1],flush=True)
    pd.DataFrame(R,columns='outcome predictor species effect low high lambda'.split()).to_csv(OUTD+'/zeros_and_offsets.csv',index=False)
def minimum():
    R=[]
    for k in (5,10,20,50):
        d=D[(D.arrays>=k)&np.isfinite(D.y_long_arrays)]
        for pr in ('doubling of genome size','10 °C of growth temperature'):
            e=d if pr[0]=='d' else d[d.growth_temperature.notna()]; x=[size(e)] if pr[0]=='d' else [e.growth_temperature.values/10,size(e)]; b,s,l=fit(e,x+base(e),e.y_long_arrays.values,1); R.append((k,pr,len(e),*ci(b[0],s[0]),2*stats.norm.sf(abs(b[0]/s[0])),l)); print(R[-1],flush=True)
    pd.DataFrame(R,columns='minimum_loci predictor species odds_ratio low high p lambda'.split()).to_csv(OUTD+'/minimum_number_of_loci.csv',index=False)
def insertions():
    CL=['Toxin-antitoxin','Restriction-modification','Transposase, integrase','Phage']; N=np.column_stack([np.asarray((X[:,np.flatnonzero(F.gene_class==c)]>0).sum(1)).ravel() for c in CL]).astype(float); col=lambda f:np.asarray(X[:,F.index[F.family==f][0]].todense()).ravel()>0
    fam=[f for f in F.family if f.startswith('TIGR02436') or f=='four helix bundle protein'][:1]; gx=[f for f in F.family if 'GxxExxY' in f][:1]; print(fam,gx); I=np.column_stack([col(fam[0]),col(gx[0])]).astype(float); R=[]
    big=D.order.value_counts().index[:10]; S=[('all species',np.ones(len(D),bool),0),('complete genomes',(D.draft==0).values,0),('draft genomes',(D.draft==1).values,0),('species with growth temperature, not adjusted for it',D.growth_temperature.notna().values,0),('species with growth temperature, adjusted for it',D.growth_temperature.notna().values,1)]+[(f'without {o}',(D.order!=o).values,0) for o in big]
    for nm,m,t in S:
        d=D[m]; x=[I[m][:,0],I[m][:,1]]+[zs(np.log2(1+N[m][:,j])) for j in range(4)]+[zs(size(d))]+([zs(d.growth_temperature.values)] if t else [])+base(d); b,s,l=fit(d,x,d.y_arrays.values,2)
        for i,f in enumerate(('TIGR02436','GxxExxY')): R.append((nm,f,len(d),int(I[m][:,i].sum()),*ci(b[i],s[i]),2*stats.norm.sf(abs(b[i]/s[i])),l)); print(R[-1],flush=True)
    pd.DataFrame(R,columns='species_used family species species_with fold low high p lambda'.split()).to_csv(OUTD+'/insertion_families.csv',index=False)
def draft_complete():
    CV=lambda d:[zs(size(d)),zs(d.gcf.values),zs(d.gcf.values)**2,zs(np.log2(d.n_families.values))]; ix={f:i for i,f in enumerate(F.family)}; R=[]
    for o in ('arrays','gc_tracts','at_tracts','units_2_4bp','all_STRs'):
        t=pd.read_csv(f'{G37}/families_{o}.csv.gz')
        for f in t[t.passes].family:
            v=np.asarray(X[:,ix[f]].todense()).ravel().astype(float); r=[]
            for k in (0,1): m=(D.draft==k).values; d=D[m]; b,s,l=fit(d,[v[m]]+CV(d),d['y_'+o].values,1,.95); r+=[b[0],s[0],int(v[m].sum())]
            R.append((o,f,*r)); print(R[-1],flush=True)
    R=pd.DataFrame(R,columns='measure family effect_complete se_complete n_complete effect_draft se_draft n_draft'.split()); R.to_csv(OUTD+'/complete_and_draft_genomes.csv',index=False); print('same sign',int((R.effect_complete*R.effect_draft>0).sum()),'of',len(R))
if __name__=='__main__': zeros(); minimum(); insertions(); draft_complete()
