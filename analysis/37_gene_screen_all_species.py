"""Which gene families, repair genes and pathways go with the number and the length of STRs, over all 24,891 annotated species at once.

python 37_gene_screen_all_species.py <7_Intermediate_files/gene_screen> <output folder> [--resume] [--strict]

Reads   species.csv.gz (one genome per species: size, GC content, type of assembly, taxonomy, repeat counts and outcomes),
        presence.npz (species x gene families, 0/1), families.csv.gz (family names and classes), sets.csv.gz (pathway membership),
        repair_genes.csv (genes and the family names that define them); bac.tree.gz and ar.tree.gz (GTDB release 232).
Writes  families_<outcome>.csv.gz, pathways_<outcome>.csv, repair_genes_<outcome>.csv
--resume keeps the measures that an earlier, interrupted run finished; without it everything is computed again.
--strict draws the random sets only from the 301 families closest in prevalence (see pathways in src/genescreen.py).
Needs about 12 GB of memory and half an hour on four processors."""
import os,sys,gc,time,numpy as np,pandas as pd,scipy.linalg as sla
from scipy import stats,sparse
HERE=os.path.dirname(os.path.abspath(__file__)); IN,OUTD=sys.argv[1:3]; os.makedirs(OUTD,exist_ok=True); import gzip,shutil,subprocess; CODE=os.path.join(HERE,'..')
for f in ('bac.tree','ar.tree'):   # src/strlib.py reads the trees from the folder above src
    if not os.path.exists(f'{CODE}/{f}'):
        with gzip.open(f'{IN}/{f}.gz') as a,open(f'{CODE}/{f}','wb') as b: shutil.copyfileobj(a,b)
if not os.path.exists(CODE+'/src/pic2.so'): subprocess.run(['make','-C',CODE,'src/pic2.so'],check=True)
sys.path.insert(0,CODE+'/src'); import strlib as SL, genescreen as GS
t0=time.time(); say=lambda *a:print(*a,f'[{time.time()-t0:.0f} s]',flush=True)
D=pd.read_csv(IN+'/species.csv.gz'); X=sparse.load_npz(IN+'/presence.npz').tocsc(); FAM=pd.read_csv(IN+'/families.csv.gz'); SETS=pd.read_csv(IN+'/sets.csv.gz'); RG=pd.read_csv(IN+'/repair_genes.csv')
SL.ordlab=D.set_index('tip')[['order','class','phylum']]; zz=lambda v:(v-v.mean())/v.std()

def mixed(d,X,ys,lam,cov,minn=100):
    """contrasts, similarity of species in gene content (through its eigenvalues) and the screen object"""
    n1=np.asarray((X>0).sum(0)).ravel(); use=np.flatnonzero((n1>=minn)&(n1<=len(d)-minn)); tips=list(d.tip); T=SL.Tree(tips); P=np.empty((T.n-1,len(use)),np.float32)
    for i in range(0,len(use),1500): P[:,i:i+1500]=T.pic(np.asarray(X[:,use[i:i+1500]].todense(),float),lam)[0]
    C=T.pic(cov,lam)[0]; q0=np.linalg.qr(C)[0]; P-=(q0@(q0.T@P)).astype(np.float32); sd=np.sqrt((P**2).mean(0)); P/=sd; n,m=P.shape; say('contrasts',n,'families',m)
    if n>=m:
        G=np.zeros((m,m),np.float32)
        for i in range(0,m,4000): G[:,i:i+4000]=P.T@P[:,i:i+4000]
        G/=m; ev,EV=sla.eigh(G,overwrite_a=True,check_finite=False,driver='evd'); ev=np.maximum(ev,0)
    else:
        G=np.zeros((n,n),np.float32)
        for i in range(0,m,3000): G+=P[:,i:i+3000]@P[:,i:i+3000].T
        G/=m; ev,U=sla.eigh(G,overwrite_a=True,check_finite=False,driver='evd'); k=ev>1e-6*ev.max(); ev=ev[k]; EV=(P.T@U[:,k])/np.sqrt(ev*m)
    del G; gc.collect(); say('eigenvalues'); return T,use,n1[use],sd,GS.Screen(P,sd,ev,EV,C,SL.clusters(T,tips))

def families(M,y,sd,use,npres):
    """effect of the presence of each family; two z values: from the model, divided by the square root of its median inflation, and robust to clades"""
    r=M.families(y); infl=max(np.median(r['zm']**2)/.4549,1); r['z']=r['zm']/np.sqrt(infl); p=2*stats.norm.sf(abs(r['z'])); q=GS.bh(p); pr=2*stats.t.sf(abs(r['zr']),M.ng-1)
    t=pd.DataFrame(dict(family=FAM.family.values[use],gene_class=FAM.gene_class.values[use],species_with=npres,fold=2**r['b'],log2_effect=r['b'],se_model=r['b']/r['z'],se_clade=r['b']/r['zr'],z_model=r['z'],z_clade=r['zr'],p=p,q=q,p_clade=pr)); t['passes']=(t.q<.05)&(t.p_clade<.01); return r,t,infl

def solve(M,Y,h):
    Y=np.asarray(Y,np.float32); d=h*M.ev+1-h; w=np.where(M.pos,(1/d-1/(1-h))/np.maximum(M.ev,1e-12),0).astype(np.float32); U=M.EV.T@(M.P.T@Y)/np.float32(np.sqrt(M.m)); return Y/np.float32(1-h)+M.P@(M.EV@(w[:,None]*U))/np.float32(np.sqrt(M.m))

def genes(M,T,X,use,y,h,s2,lam):
    """single genes defined by one or more family names, or complexes that need several parts; all their families are taken out of the background"""
    pos=pd.Series(np.arange(len(use)),use); idx={f:i for i,f in enumerate(FAM.family)}; y=M.rest(y)[:,0]; out=[]; L=[]
    for g,x in RG.groupby('gene',sort=False):
        parts=[[idx[f] for f in z.family] for _,z in x.groupby('part')]; v=np.min([np.asarray(X[:,l].sum(1)).ravel()>0 for l in parts],0).astype(float)
        if 100<=v.sum()<=len(v)-100: L.append((x.system.iloc[0],g,v,pos.reindex(sum(parts,[])).dropna().values.astype(int)[:40]))
    C=M.rest(T.pic(np.column_stack([v for *_,v,_ in L]),lam)[0]); J=np.unique(np.concatenate([j for *_,j in L])); at=pd.Series(np.arange(len(J)),J); VP=solve(M,M.P[:,J],h); VC=solve(M,C,h).astype(float); Vy0=solve(M,y[:,None],h)[:,0].astype(float)
    for i,(s,g,v,j) in enumerate(L):
        c,Vx,Vy=C[:,i],VC[:,i],Vy0
        if len(j): W=VP[:,at[j].values].astype(float); Ki=np.linalg.inv(np.eye(len(j))*M.m/h-M.P[:,j].astype(float).T@W); Vx=Vx+W@(Ki@(W.T@c)); Vy=Vy+W@(Ki@(W.T@y))
        xx=c@Vx; b=c@Vy/xx; se=np.sqrt(s2/xx); r=Vy-b*Vx; cr=np.sqrt((np.bincount(M.cl,c*r,minlength=M.ng)**2).sum()*M.ng/(M.ng-1))/xx; e=max(se,cr); out.append((s,g,int(v.sum()),2**b,b,se,cr,2*stats.t.sf(abs(b/e),M.ng-1)))
    t=pd.DataFrame(out,columns='system gene species_with fold log2_effect se_model se_clade p'.split()); t['q']=GS.bh(t.p); return t

def sets(M,r,use,npres):
    pos=pd.Series(np.arange(len(use)),FAM.family.values[use]); s=SETS.assign(j=pos.reindex(SETS.family).values).dropna(); k=s.groupby(['source','name'],sort=False).ngroup().values; key=s.drop_duplicates(['source','name'])[['source','name']].values
    mem=sparse.csr_matrix((np.ones(len(s)),(k,s.j.astype(int))),shape=(len(key),len(use))); x=GS.pathways(M,r,mem,npres,strict='--strict' in sys.argv); t=pd.DataFrame(dict(source=[key[i][0] for i in x['index']],name=[key[i][1] for i in x['index']],families=x['k'],log2_effect_per_family=x['b'],se=x['se'],z=x['z'],z_random_mean=x['mean'],z_random_sd=x['sd'],z_calibrated=(x['z']-x['mean'])/x['sd'],random_sets=x['n'],p=x['p']))
    t['q']=t.groupby('source').p.transform(GS.bh); t['q_all_groups']=GS.bh(t.p); return t.sort_values('p')

if __name__=='__main__':
    cov=lambda d:np.column_stack([zz(np.log2(d.bp.values)),zz(d.gcf.values),zz(d.gcf.values)**2,zz(np.log2(d.n_families.values)),d.draft.values.astype(float)])
    lam=.95; T,use,npres,sd,M=mixed(D,X,None,lam,cov(D))
    for o in ('arrays','gc_tracts','at_tracts','units_2_4bp','all_STRs'):
        if '--resume' in sys.argv and os.path.exists(f'{OUTD}/repair_genes_{o}.csv'): continue
        y=T.pic(D['y_'+o].values.astype(float),lam)[0][:,0]; r,t,infl=families(M,y,sd,use,npres); t.sort_values('p').to_csv(f'{OUTD}/families_{o}.csv.gz',index=False); sets(M,r,use,npres).to_csv(f'{OUTD}/pathways_{o}.csv',index=False); genes(M,T,X,use,y,r['h'],r['s2'],lam).to_csv(f'{OUTD}/repair_genes_{o}.csv',index=False); say(o,'share of variance from gene content',r['h'],'inflation',round(infl,2),'families that pass',int(t.passes.sum()))
    del M; gc.collect(); ok=np.isfinite(D.y_long_arrays.values); d=D[ok].reset_index(drop=True); c=np.column_stack([cov(d),zz(np.log2(d.arrays.values))]); T,use,npres,sd,M=mixed(d,X.tocsr()[ok].tocsc(),None,.9,c)
    y=T.pic(d.y_long_arrays.values.astype(float),.9)[0][:,0]; r,t,infl=families(M,y,sd,use,npres); t.sort_values('p').to_csv(f'{OUTD}/families_long_arrays.csv.gz',index=False); sets(M,r,use,npres).to_csv(f'{OUTD}/pathways_long_arrays.csv',index=False); say('long arrays: inflation',round(infl,2),'families that pass',int(t.passes.sum()))
