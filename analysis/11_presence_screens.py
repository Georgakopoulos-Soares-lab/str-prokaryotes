# Presence or absence of gene families against number and length of repeats (Fig. 8c,d)
# These are the analysis cells in the order they were run. Run 00_setup.py first, in the same Python session.

# ---- Look at the saved integration tables and gene-count tables for the unit-number screen

I=pickle.load(open(N+'/integ.pkl','rb')); print(desc(I)); 
TB=pickle.load(open(N+'/tables_b.pkl','rb')); print(desc(TB)); print(TB[0].head(2).to_string()); print(TB[1][:3],list(TB[3].items())[:3])
g=pickle.load(open(sorted(glob.glob(N+'/gpd/*.pk'))[0],'rb')); print(desc(g)); print(str(g)[:600]); print(len(glob.glob(N+'/gpd/*.pk')))
SC=pd.read_pickle(N+'/SC.pkl'); print(SC.head(3).T.to_string())


# ---- Screen gene-family presence or absence against the number of units per array, in finished genomes and in new species

import strlib as SL; from scipy import stats,sparse
AL=I['AL']; V=I['V']; print([c for c in V.columns if c.startswith('arr') or c in('a5','a7')],V.index[:2].tolist(),AL.index[:2].tolist(),AL.sp.head(2).tolist())
SL.ordlab=AL.set_index('tip')[['order','class','phylum']]; SL.ordlab=SL.ordlab[~SL.ordlab.index.duplicated()]
idn=dict(zip(SC.name,range(len(SC)))); FA=TB[1]; names_f={v:k for k,v in TB[3].items()}
mp=np.full(max(names_f)+1,-1); 
for i,nm in names_f.items(): mp[i]=idn.get(nm,-1)
ga_=TB[0].asm.values; k=mp[FA[:,1]]; m=k>=0; gpos=pd.Series(range(len(Q)),Q.index).reindex(ga_).values
XF=sparse.csr_matrix((np.ones(m.sum(),np.float32),(gpos[FA[m,0]].astype(int),k[m])),shape=(len(Q),len(SC)))
print(XF.shape,XF.nnz)
f=N+'/XN.npz'
if not os.path.exists(f):
    r_=[];c_=[];an=[]; t0=time.time()
    for gi,p in enumerate(sorted(glob.glob(N+'/gpd/*.pk'))):
        a=os.path.basename(p)[:-3]; an.append(a); s={idn.get(c[4],-1) for c in pickle.load(open(p,'rb'))[1] if c[4]}; s.discard(-1); r_+= [gi]*len(s); c_+=list(s)
    np.savez(f,r=np.array(r_,np.int32),c=np.array(c_,np.int32),an=np.array(an)); print(round(time.time()-t0))
z=np.load(f); XN=sparse.csr_matrix((np.ones(len(z['r']),np.float32),(z['r'],z['c'])),shape=(len(z['an']),len(SC))); anN=pd.Series(range(len(z['an'])),z['an']); print(XN.shape,XN.nnz)


# ---- Fit the screen with phylogenetic contrasts and compare finished genomes with new species

def screen(y,cov,X,tips,minn=60,chunk=1500):  # phylogenetic regression of y on each column of X (0/1) with covariates; larger of ordinary and clade-robust error
    T=SL.Tree(tips); r0=SL.gls(T,y,cov,tips); lam=r0['lam']; C,_=T.pic(np.column_stack([y,cov]),lam); q,_=np.linalg.qr(C[:,1:]); yr=C[:,0]-q@(q.T@C[:,0]); cl=SL.clusters(T,tips); ng=cl.max()+1; S_=sparse.csr_matrix((np.ones(len(cl)),(cl,np.arange(len(cl))))); n=len(y); df=n-2-cov.shape[1]
    npres=np.asarray(X.sum(0)).ravel(); use=np.flatnonzero((npres>=minn)&(npres<=n-minn)); out=[]
    for i in range(0,len(use),chunk):
        u=use[i:i+chunk]; D_=np.asarray(X[:,u].todense(),float); P,_=T.pic(D_,lam); P-=q@(q.T@P); xx=(P**2).sum(0); b=P.T@yr/xx; R=yr[:,None]-P*b; s2=(R**2).sum(0)/df; se=np.sqrt(s2/xx); M=S_@(P*R); cr=np.sqrt((np.asarray(M)**2).sum(0)*ng/(ng-1))/xx; s=np.maximum(se,cr); p=2*stats.t.sf(abs(b/s),min(df,ng-1)); out.append(np.column_stack([u,npres[u],b,s,p]))
    o=pd.DataFrame(np.concatenate(out),columns='fam n b se p'.split()); o['fam']=o.fam.astype(int); return o.set_index('fam'),lam,n,r0
def covs(bp_,gc_): l=np.log2(bp_); g=(gc_-gc_.mean())/gc_.std(); return np.column_stack([(l-l.mean())/l.std(),g,g**2])
# outcome: log2 odds that an array of 5-9 bp units has at least six copies, in species with at least five arrays
qf=Q[['tip','bp','gcf']].copy(); qf['arr']=FT.arr.reindex(Q.index); qf['arr6']=FT.arr6.reindex(Q.index); qf['i']=range(len(Q)); qf=qf[(qf.arr>=5)&qf.tip.isin(SL.tipi)&qf.tip.isin(SL.ordlab.index)]; qf['y']=np.log2((qf.arr6+.5)/(qf.arr-qf.arr6+.5))
vv=V[V.columns]; vv=vv.loc[:,~vv.columns.duplicated()]; src=vv.index if str(vv.index[0]).startswith('GC') else vv.ncbi_acc
print(len(qf), qf.y.describe().round(2).to_dict())
aN=pd.Index(z['an']); vi=vv.copy(); vi['acc']=[str(x)[3:] if str(x)[:3] in('RS_','GB_') else str(x) for x in (vv.rep if 'rep' in vv else vv.index)]; print(vi.acc.head(2).tolist(), vi.acc.isin(aN).sum())
AI=AL[AL.layer.astype(str).str.lower().str.contains('iso|draft')|(AL.draft==1)&(AL.mag==0)]; print(AL.layer.value_counts().to_dict(),len(AI))


# ---- Run the unit-number screen in both sets of species

vi['acc']=vi.index.astype(str); print(vi.acc.isin(aN).sum(), vi.gc_percentage.head(2).tolist(), vi.tip.head(2).tolist())
def bh(p): p=np.asarray(p); o=np.argsort(p); q=np.empty(len(p)); q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; return np.minimum(q,1)
def gcorr(u):
    z_=stats.norm.isf(np.maximum(u.p,1e-300)/2); g=np.median(z_**2)/.4549; u['pg']=2*stats.norm.sf(z_/np.sqrt(max(g,1))); u['q']=bh(u.p); u['qg']=bh(u.pg); return round(g,2),int((u.q<.05).sum()),int((u.qg<.05).sum())
dN=vi[['tip','acc','gcf','arr','arr6']].assign(bp=vi.bp2); dN=dN[dN.tip.isin(set(AI.tip))]; dN,XNs=prep(dN,anN,XN); print(len(dF),len(dN))
yy=lambda d:np.log2((d.arr6+.5)/(d.arr-d.arr6+.5)).values.astype(float)
t0=time.time(); U1,l1,n1,r1=screen(yy(dF),covs(dF.bp.values,dF.gcf.values),XFs,list(dF.tip)); U2,l2,n2,r2=screen(yy(dN),covs(dN.bp.values,dN.gcf.values),XNs,list(dN.tip)); print(round(time.time()-t0),len(U1),l1,n1,len(U2),l2,n2); print('size effect on share',r1['b'][:1],r1['p'][:1],r2['b'][:1],r2['p'][:1]); print(gcorr(U1),gcorr(U2))
UJ=U1.join(U2,rsuffix='_new',how='left'); UJ['name']=SC.name.values[UJ.index]; h=UJ[UJ.qg<.05].sort_values('p'); hh=h[h.n_new.notna()]; print('same direction',(np.sign(hh.b)==np.sign(hh.b_new)).sum(),'of',len(hh),'p<.05',((np.sign(hh.b)==np.sign(hh.b_new))&(hh.p_new<.05)).sum())
print(h.head(25)[['name','n','b','p','qg','n_new','b_new','p_new']].round(4).to_string())
j=UJ[UJ.n_new.notna()]; print('all',stats.spearmanr(j.b/j.se,j.b_new/j.se_new)[:2])
for nm in ('DNA mismatch repair protein MutS$','DNA mismatch repair endonuclease MutL','NucS','^four helix bundle protein$'): 
    q_=UJ[UJ.name.str.contains(nm)]; print(q_[['name','n','b','se','p','b_new','se_new','p_new']].round(3).to_string(header=False))
pickle.dump((UJ,dF,dN),open(N+'/unitscreen.pkl','wb'))


# ---- Combine both sets for the unit-number screen and run presence or absence against array number

def combine(A,B):
    J=A.join(B,rsuffix='_new',how='inner'); w1,w2=1/J.se**2,1/J.se_new**2; J['bc']=(J.b*w1+J.b_new*w2)/(w1+w2); J['sec']=1/np.sqrt(w1+w2); z_=(J.bc/J.sec).values; g=max(np.median(z_**2)/.4549,1); J['pc']=2*stats.norm.sf(abs(z_)); J['pcg']=2*stats.norm.sf(abs(z_)/np.sqrt(g)); J['qc']=bh(J.pcg); J['name']=SC.name.values[J.index]; J['robust']=(J.qc<.05)&(J.p<.05)&(J.p_new<.05)&(np.sign(J.b)==np.sign(J.b_new)); return J,round(g,2)
JU,g=combine(U1,U2); r=JU[JU.robust].sort_values('pc'); print(g,(JU.qc<.05).sum(),len(r),(r.bc>0).sum()); print(r[['name','n','n_new','b','b_new','bc','p','p_new','qc']].round(4).to_string())
# presence or absence against the number of arrays
Fa=Q[['tip','bp','gcf']].copy(); Fa['arr']=FT.arr.reindex(Q.index); Fa['acc']=Q.index; Fa=Fa[Fa.tip.isin(SL.tipi)&Fa.tip.isin(SL.ordlab.index)]; Na=vi[['tip','acc','gcf','arr_c']].assign(bp=vi.bp2); Na=Na[Na.tip.isin(set(AI.tip))&Na.acc.isin(aN)&Na.tip.isin(SL.tipi)&Na.tip.isin(SL.ordlab.index)].drop_duplicates('tip')
X1=XF[pd.Series(range(len(Q)),Q.index).reindex(Fa.acc).values]; X2=XN[anN.reindex(Na.acc).values.astype(int)]
P1_,la,na_,_=screen(np.log2(Fa.arr.values+.5),covs(Fa.bp.values,Fa.gcf.values),X1,list(Fa.tip)); P2_,lb,nb_,_=screen(np.log2(Na.arr_c.values+.5),covs(Na.bp.values,Na.gcf.values),X2,list(Na.tip)); print(na_,nb_,la,lb,gcorr(P1_),gcorr(P2_))
JP,g=combine(P1_,P2_); r2_=JP[JP.robust].sort_values('pc'); h=P1_[P1_.qg<.05]; hh=JP.loc[JP.index.isin(h.index)]; print(g,(JP.qc<.05).sum(),len(r2_),(r2_.bc>0).sum(),'discovery',len(h),'tested',len(hh),'same',(np.sign(hh.b)==np.sign(hh.b_new)).sum(),'p<.05',((np.sign(hh.b)==np.sign(hh.b_new))&(hh.p_new<.05)).sum())
print(r2_.head(30)[['name','n','n_new','b','b_new','p','p_new','qc']].round(4).to_string())
m=JU.index.intersection(JP.index); print('effects on number vs units',stats.spearmanr(JU.bc[m]/JU.sec[m],JP.bc[m]/JP.sec[m])[:2]); pickle.dump((JU,JP),open(N+'/unitscreen2.pkl','wb'))
print(subprocess.run(f'tail -2 {N}/case.log; cat {N}/cases_run.log; ls {N}/win | wc -l',shell=True,capture_output=True,text=True).stdout)

