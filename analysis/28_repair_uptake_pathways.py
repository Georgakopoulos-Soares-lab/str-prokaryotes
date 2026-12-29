"""Presence of 74 repair, recombination, uptake and exchange genes against STR measures, with tests in subsets of species (Fig. 4, Supplementary Fig. 9, Supplementary Data 9)

Original analysis cells in the order they were run. Run 00_setup.py first, in the same Python session.
"""

# ---- Load libraries and look at the case-study data
import time,gc
from scipy import stats,sparse
sys.path.insert(0,N+'/src'); import strlib as SL, cases, caselib as CL, genecls, natfig as nf
print(sh(f'du -sh {N}/* | sort -h | tail -20; ls {N}/fna | head -3; ls {N}/fna | wc -l; ls {N}/fna2 | head -3; ls {N}/fna2 | wc -l; ls -la {N}/case/*.pk | head -30; ls {N}/bulk | head -3'))
CSx=pd.read_pickle(N+'/case/CS.pkl'); print(CSx.groupby('case').size())
d=pickle.load(open(N+'/case/an_Neisseria_meningitidis.pk','rb')); print({k:(type(v).__name__,getattr(v,'shape',None) or (len(v) if hasattr(v,'__len__') else v)) for k,v in d.items()}); print(d['U'].head(2).T); print(d['L'].head(2).T if 'L' in d else '')
o=pickle.load(open(N+'/case/out_Neisseria_meningitidis.pk','rb')); print({k:(type(v).__name__,getattr(v,'shape',None) or (len(v) if hasattr(v,'__len__') else v)) for k,v in o.items()}); print(o['R'][:3])

# ---- Load genome tables and gene positions
t0=time.time(); I=pickle.load(open(N+'/integ.pkl','rb')); print(type(I),list(I) if isinstance(I,dict) else ''); AL=I['AL']; V=I['V']; print(AL.shape,AL.columns.tolist()); print(V.columns.tolist()[:80])
FT=pd.read_pickle(N+'/FT.pkl'); print(FT.columns.tolist()); Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']; print(Q.shape,Q.columns.tolist())
Z=np.load(N+'/panelgenes.npz'); GT=Z['GT']; HT=Z['HT']; plist=Z['pl']; panel=Z['panel']; print((panel==Q.index.values).all(),GT[:2],HT[:2]); HC='gi ri st ln k cp c where fam gs ge gstr ufam ustr udist dfam dstr ddist base'.split()
pid={p:i for i,p in enumerate(plist)}; print(time.time()-t0, sh('free -g|head -2')); print(open(FD+'/log').read()[-200:],len(os.listdir(FD)))

# ---- Map repair, recombination and uptake genes in all species
SC=SC.reset_index(drop=True); names=SC.name.values; idn={n:i for i,n in enumerate(names)}
KO_of={names[i]:P2K.get(pid.get(names[i],-9),[]) for i in range(len(names))}
print(sum(len(v)>0 for v in KO_of.values()))
mp=np.array([idn.get(p,-1) for p in plist]+[-1]); g_=GT[:,0]; f_=mp[GT[:,5]]; m=f_>=0
XF=sparse.csr_matrix((np.ones(m.sum(),np.float32),(g_[m],f_[m])),shape=(len(Q),len(names)))
z=np.load(N+'/XN.npz'); XN=sparse.csr_matrix((np.ones(len(z['r']),np.float32),(z['r'],z['c'])),shape=(len(z['an']),len(names))); anN=pd.Series(range(len(z['an'])),z['an']); print(XF.shape,XF.nnz,XN.shape,XN.nnz)
G=collections.OrderedDict()
def add(sysn,**kv):
    for g,k in kv.items(): G[g]=(sysn,[k] if isinstance(k,str) else k)
add('Mismatch repair',mutS='K03555',mutL='K03572',mutH='K03573',nucS='K07503',mutS2='K07456',uvrD='K03657',dam='K06223')
add('Base excision repair',ung=['K03648'],udg4='K21929',mutM='K10563',mutY='K03575',nth='K10773',nei='K05522',xthA='K01142',nfo='K01151',alkA='K01247',tag='K01246')
add('Nucleotide excision repair',uvrA='K03701',uvrB='K03702',uvrC='K03703',mfd='K03723')
add('Homologous recombination',recA='K03553',recB='K03582',recC='K03583',recD='K03581',addA='K16898',addB='K16899',recF='K03629',recO='K03584',recR='K06187',recJ='K07462',recN='K03631',recQ='K03654',recG='K03655',ruvA='K03550',ruvB='K03551',ruvC='K01159',recU='K03700',recX='K03565',radA='K04485',sbcC='K03546',sbcD='K03547',priA='K04066')
add('End joining',ku='K10979',ligD='K01971')
add('SOS response and translesion synthesis',lexA='K01356',dinB='K02346',umuC='K03502',umuD='K03503',dnaE2='K14162',imuB='K14161',polB='K02336',dinG='K03722')
add('Direct reversal and nucleotide pool',phrB='K01669',ogt='K00567',ada='K10778',alkB='K03919',splB='K03716',mutT='K03574',dut='K01520',mazG=['K02428','K04765'])
add('Replication and nucleases',polA='K02335',dnaQ='K02342',polC='K03763',xseA='K03601',xseB='K03602',sbcB='K01141',rnhA='K03469',rnhB='K03470',topA='K03168',topB='K03169')
add('DNA uptake',comEA='K02237',comEC='K02238',comFC='K02242',comFA='K02240',dprA='K04096',coiA='K06198',comM='K07391',comGA='K02243',tfoX='K07343',pilQ='K02666',pilT='K02669',cinA=['K03742','K03743'])
add('Conjugation and defence',virB4='K03199',virB11='K03196',virD4='K03205',cas1='K15342',cas3='K07012',hsdR='K01153',hsdS='K01154')
inv=collections.defaultdict(list)
for i,n in enumerate(names):
    for k in KO_of[n]: inv[k].append(i)
rows=[]
for g,(s,ks) in G.items():
    ix=sorted({i for k in ks for i in inv.get(k,[])}); a=(np.asarray(XF[:,ix].sum(1)).ravel()>0).mean() if ix else np.nan; b=(np.asarray(XN[:,ix].sum(1)).ravel()>0).mean() if ix else np.nan; rows.append((g,s,len(ix),round(a,3),round(b,3),[names[i] for i in ix][:4]))
R=pd.DataFrame(rows,columns='gene system fams fin new names'.split()); pd.set_option('display.width',250,'display.max_colwidth',150); print(R.to_string())

# ---- Define repair, recombination and uptake genes by annotated name
DEF=collections.OrderedDict([
('Mismatch repair',{'mutS':r'^DNA mismatch repair protein MutS$|^MutS family DNA mismatch repair protein$','mutL':r'^DNA mismatch repair endonuclease MutL|^DNA mismatch repair protein MutL|^DNA mismatch repair protein$','mutH':r'MutH$','nucS':r'^endonuclease NucS','mutS2':r'^endonuclease MutS2','uvrD':r'^DNA helicase II$|^DNA helicase PcrA$|^DNA helicase UvrD$|^UvrD-helicase domain','dam':r'^Dam family site-specific|^DNA adenine methylase'}),
('Base excision repair',{'ung':r'^uracil-DNA glycosylase','mutM':r'formamidopyrimidine glycosylase|^Fpg/Nei','mutY':r'^A/G-specific adenine glycosylase','nth':r'^endonuclease III$','nei':r'^endonuclease VIII','xthA':r'^exodeoxyribonuclease III','nfo':r'^deoxyribonuclease IV$','alkA/tag':r'3-methyladenine glycosylase'}),
('Nucleotide excision repair',{'uvrABC':None,'mfd':r'^transcription-repair coupling'}),
('Homologous recombination',{'recA':r'^recombinase RecA','recBCD':None,'addAB':None,'recF':r'repair protein RecF','recO':r'^DNA repair protein RecO','recR':r'mediator RecR','recJ':r'exonuclease RecJ','recN':r'^DNA repair protein RecN','recQ':r'^DNA helicase RecQ|^RecQ family ATP|helicase RecQ','recG':r'helicase RecG','ruvC':r'resolvase RuvC','recU':r'resolvase RecU','recX':r'RecX','radA':r'^DNA repair protein RadA','sbcCD':None,'priA':r'primosomal protein N|helicase PriA'}),
('End joining',{'ku':r'^non-homologous end joining protein Ku|^Ku protein','ligD':r'^DNA ligase D|end-joining DNA ligase'}),
('SOS response and translesion synthesis',{'lexA':r'^transcriptional repressor LexA','dinB':r'^DNA polymerase IV$','umuCD':r'polymerase V ','dnaE2':r'^error-prone DNA polymerase','imuA':r'protein ImuA','polB':r'^DNA polymerase II$','cho':r'excinuclease Cho'}),
('Damage reversal and nucleotide pool',{'phrB':r'photolyase','ogt/ada':r'O6-methylguanine|methylated-DNA--\[protein\]','alkB':r'AlkB','mutT':r'MutT$|8-oxo-dGTP','dut':r'^dUTP diphosphatase','mazG':r'MazG'}),
('Replication and nucleases',{'polA':r'^DNA polymerase I$','dnaQ':r'subunit epsilon$','polC':r'^PolC-type','xseAB':r'^exodeoxyribonuclease VII large','sbcB':r'^exodeoxyribonuclease I$','rnhA':r'^ribonuclease HI$','rnhB':r'^ribonuclease HII$','rnhC':r'^ribonuclease HIII$','topB':r'^DNA topoisomerase III$|^DNA topoisomerase 3$'}),
('DNA uptake',{'comEC':r'ComEC','comEA':r'^ComEA family','dprA':r'^DNA-processing protein DprA|^DNA-protecting protein DprA','comF':r'^ComF family protein|^ComFC family','comFA':r'ComFA$','coiA':r'^competence protein CoiA','comM':r'^YifB family Mg','comG pilus':r'^competence type IV pilus ATPase ComGA|competence type IV pilus major pilin ComGC','tfoX':r'^TfoX/Sxy','pilQ':r'^type IV pilus secretin','pilT':r'twitching motility protein PilT'}),
('Conjugation and defence',{'relaxase':r'relaxase','virB4':r'^VirB4 family|conjugal transfer protein TrbE|TraC family protein','type I RM':r'^type I restriction endonuclease subunit R|^HsdR family type I|type I restriction enz.me subunit R','cas1':r'Cas1[a-f]?$','integrase':r'site-specific integrase|tyrosine-type recombinase','transposase':r'transposase'})])
def ixs(rx): r=re.compile(rx); return [i for i,n in enumerate(names) if r.search(n)]
SUB={'uvrABC':[r'^excinuclease ABC subunit (Uvr)?A$',r'^excinuclease ABC subunit (Uvr)?B$',r'^excinuclease ABC subunit (Uvr)?C$'],'recBCD':[r'^exodeoxyribonuclease V subunit beta',r'^exodeoxyribonuclease V subunit gamma'],'addAB':[r'AddA$',r'AddB$'],'sbcCD':[r'SbcC|subunit C$.*exonuclease|^AAA family ATPase SbcC|exonuclease subunit SbcC',r'SbcD|exonuclease SbcCD subunit D|exonuclease subunit SbcD']}
look(r'SbcC|SbcD|SMC family ATPase|nuclease SbcCD',20); look(r'LigD|UmuC|8-oxo|MutT|MazG|ribonuclease H|relaxase|Cas1',25)
Xg={}; Xn={}; info=[]
for s,D_ in DEF.items():
    for g,rx in D_.items():
        ls=[ixs(r) for r in (SUB[g] if rx is None else [rx])]; Xg[g]=np.min([np.asarray(XF[:,i].sum(1)).ravel()>0 for i in ls],0).astype(float); Xn[g]=np.min([np.asarray(XN[:,i].sum(1)).ravel()>0 for i in ls],0).astype(float); info.append((s,g,sum(map(len,ls)),Xg[g].mean(),Xn[g].mean()))
INF=pd.DataFrame(info,columns='system gene families finished new'.split()); print(INF.round(3).to_string())

# ---- Phylogenetic regression of STR measures on repair and uptake genes
i=ixs(r'junction endodeoxyribonuclease RuvC|resolvase RuvC|^crossover junction endo'); print([names[j] for j in i])
Xg['ruvC']=(np.asarray(XF[:,i].sum(1)).ravel()>0).astype(float); Xn['ruvC']=(np.asarray(XN[:,i].sum(1)).ravel()>0).astype(float)
genes_=[g for D_ in DEF.values() for g in D_]; sysof={g:s for s,D_ in DEF.items() for g in D_}
SL.ordlab=AL.set_index('tip')[['order','class','phylum']]; SL.ordlab=SL.ordlab[~SL.ordlab.index.duplicated()]
def screen(y,cov,X,tips,minn=60,chunk=1500):
    T=SL.Tree(tips); r0=SL.gls(T,y,cov,tips); lam=r0['lam']; C,_=T.pic(np.column_stack([y,cov]),lam); q,_=np.linalg.qr(C[:,1:]); yr=C[:,0]-q@(q.T@C[:,0]); cl=SL.clusters(T,tips); ng=cl.max()+1; S_=sparse.csr_matrix((np.ones(len(cl)),(cl,np.arange(len(cl))))); n=len(y); df=n-2-cov.shape[1]
    npres=np.asarray(X.sum(0)).ravel(); use=np.flatnonzero((npres>=minn)&(npres<=n-minn)); out=[]
    for i in range(0,len(use),chunk):
        u=use[i:i+chunk]; D_=np.asarray(X[:,u].todense() if sparse.issparse(X) else X[:,u],float); P,_=T.pic(D_,lam); P-=q@(q.T@P); xx=(P**2).sum(0); b=P.T@yr/xx; R=yr[:,None]-P*b; s2=(R**2).sum(0)/df; se=np.sqrt(s2/xx); M=S_@(P*R); cr=np.sqrt((np.asarray(M)**2).sum(0)*ng/(ng-1))/xx; s=np.maximum(se,cr); p=2*stats.t.sf(abs(b/s),min(df,ng-1)); out.append(np.column_stack([u,npres[u],b,s,p]))
    o=pd.DataFrame(np.concatenate(out),columns='fam n b se p'.split()); o['fam']=o.fam.astype(int); return o.set_index('fam'),lam,n,r0
def covs(bp_,gc_,*ex): 
    l=np.log2(bp_); g=(gc_-gc_.mean())/gc_.std(); zz=lambda v:(v-v.mean())/v.std(); return np.column_stack([zz(l),g,g**2]+[zz(e) for e in ex])
def bh(p): p=np.asarray(p,float); o=np.argsort(p); q=np.empty(len(p)); q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; return np.minimum(q,1)
nfF=np.asarray((XF>0).sum(1)).ravel(); nfN=np.asarray((XN>0).sum(1)).ravel()
F=FT.reindex(Q.index); dF=pd.DataFrame({'tip':Q.tip.values,'bp':Q.bp.values,'gcf':Q.gcf.values,'nf':nfF,'i':range(len(Q)),'y_arr':np.log2(F['arr'].values+.5),'y_oe':Q.y_oe.values,'y_gc':np.log2((F.gc8.values+.5)/(F.gc8e.values+.5)),'y_at':np.log2((F.at9.values+.5)/(F.at9e.values+.5)),'y_24':np.log2((F.n2+F.n3+F.n4).values+.5)-np.log2((F.s2+F.s3+F.s4).values+.5)}); dF=dF[dF.tip.isin(SL.tipi)&dF.tip.isin(SL.ordlab.index)&(dF.nf>0)]
AI=AL[(AL.draft==1)&(AL.mag==0)] if AL.draft.nunique()>1 else AL[AL.layer.str.contains('olate')]
v_=V.loc[:,~V.columns.duplicated()]; v_=v_[v_.index.astype(str).isin(anN.index)]; dN=pd.DataFrame({'tip':v_.tip.values,'acc':v_.index.astype(str)}); al=AL.drop_duplicates('tip').set_index('tip'); dN=dN[dN.tip.isin(set(AI.tip))&dN.tip.isin(SL.tipi)].drop_duplicates('tip'); dN['bp']=al.bp.reindex(dN.tip).values; dN['gcf']=al.gcf.reindex(dN.tip).values; dN['y_arr']=al.y_arr.reindex(dN.tip).values; dN['y_oe']=al.y_oe.reindex(dN.tip).values; dN['i']=anN.reindex(dN.acc).values.astype(int); dN['nf']=nfN[dN.i]; print(len(dF),len(dN),al.layer.value_counts().to_dict(),dN[['y_arr','y_oe']].describe().round(2).to_string())
MXF=np.column_stack([Xg[g] for g in genes_])[dF.i.values]; MXN=np.column_stack([Xn[g] for g in genes_])[dN.i.values]
res=[]
for nfx in (0,1):
    for set_,d_,M_,ys in (('finished',dF,MXF,['y_arr','y_oe','y_gc','y_at','y_24']),('new',dN,MXN,['y_arr','y_oe'])):
        for y in ys:
            ok=np.isfinite(d_[y].values); dd=d_[ok]; o,lam,n,_=screen(dd[y].values.astype(float),covs(dd.bp.values,dd.gcf.values,*([np.log2(dd.nf.values)] if nfx else [])),M_[ok],list(dd.tip),minn=100); o['gene']=[genes_[i] for i in o.index]; o['set']=set_; o['y']=y; o['nfx']=nfx; o['N']=n; o['lam']=lam; res.append(o)
RS=pd.concat(res); RS['system']=RS.gene.map(sysof); RS['q']=np.nan
for k,g in RS.groupby(['set','y','nfx']): RS.loc[(RS.set==k[0])&(RS.y==k[1])&(RS.nfx==k[2]),'q']=bh(g.p)
RS.to_pickle(N+'/scr/repair_reg.pkl')
W=RS[RS.y=='y_arr'].pivot_table(index='gene',columns=['nfx','set'],values=['b','p','n'],sort=False); W.columns=['_'.join(map(str,c)) for c in W.columns]; W=W.reindex(genes_); print(W[['n_0_finished','n_0_new','b_0_finished','p_0_finished','b_0_new','p_0_new','b_1_finished','p_1_finished','b_1_new','p_1_new']].round(4).to_string())

# ---- Summarize effects across STR measures and test genes jointly
for y in ('y_oe','y_gc','y_at','y_24'):
    a=RS[(RS.y==y)&(RS.nfx==0)]; print('==',y,a[a.q<.05].sort_values('p')[['set','gene','n','b','p','q']].round(4).to_string(header=False)); print(a[a.gene.isin(['mutS','mutL','mutH','nucS','mutS2','recA','recBCD','addAB','comEC','dprA','polA'])][['set','gene','b','se','p']].round(3).to_string(header=False))
a=RS[(RS.y=='y_arr')&(RS.nfx==0)]; P=a.pivot(index='gene',columns='set',values=['b','se','p','n']); w1,w2=1/P.se.finished**2,1/P.se['new']**2; J=pd.DataFrame({'b1':P.b.finished,'se1':P.se.finished,'p1':P.p.finished,'n1':P.n.finished,'b2':P.b['new'],'se2':P.se['new'],'p2':P.p['new'],'n2':P.n['new']}); J['bc']=(J.b1*w1+J.b2*w2)/(w1+w2); J['sec']=1/np.sqrt(w1+w2); J['pc']=2*stats.norm.sf(abs(J.bc/J.sec)); J['qc']=bh(J.pc); J['rep']=(J.qc<.05)&(J.p1<.05)&(J.p2<.05)&(np.sign(J.b1)==np.sign(J.b2)); J['system']=J.index.map(sysof); print(J[J.qc<.05].sort_values('pc').round(4).to_string()); print(J.rep.sum())
# joint
def joint(d_,M_,y,gs):
    ok=np.isfinite(d_[y].values); dd=d_[ok]; X=np.column_stack([M_[ok][:,[genes_.index(g) for g in gs]],covs(dd.bp.values,dd.gcf.values)]); T=SL.Tree(list(dd.tip)); r=SL.gls(T,dd[y].values.astype(float),X,list(dd.tip)); se=np.maximum(r['se'],r['cr'])[:len(gs)]; return pd.DataFrame({'gene':gs,'b':r['b'][:len(gs)],'se':se,'fold':2**r['b'][:len(gs)],'lo':2**(r['b'][:len(gs)]-1.96*se),'hi':2**(r['b'][:len(gs)]+1.96*se),'z':r['b'][:len(gs)]/se}),r
gs=['mutS','mutL','recQ','dnaE2','imuA','dprA','comEC','alkA/tag','type I RM','transposase','xthA']
for nme,d_,M_ in (('finished',dF,MXF),('new',dN,MXN)): t_,r=joint(d_,M_,'y_arr',gs); print(nme); print(t_.round(3).to_string())
print(pd.crosstab(MXF[:,genes_.index('dnaE2')],MXF[:,genes_.index('imuA')])); 
ph=al.phylum.reindex(dF.tip).values
for g in ('dnaE2','imuA','recQ','dprA','comEC','mutS'): x=MXF[:,genes_.index(g)]; s=pd.Series(x).groupby(ph).agg(['mean','size']); print(g,s[s['size']>150].round(2)['mean'].to_dict())

# ---- Test how robust the repair and uptake associations are
dom=al.domain.reindex(dF.tip).values; g=genes_.index('dprA'); lack=MXF[:,g]==0; print('lack',lack.sum(),pd.Series(dom[lack]).value_counts().to_dict(),pd.Series(al.phylum.reindex(dF.tip).values[lack]).value_counts().head(6).to_dict(),'median Mb',np.median(dF.bp.values[lack])/1e6,np.median(dF.bp.values[~lack])/1e6)
sel6=[genes_.index(k) for k in ('dnaE2','imuA','alkA/tag','recQ','dprA','type I RM','comEC','mutS','mutL')]
for nm,d_,M_ in (('finished',dF,MXF),('new',dN,MXN)):
    dm=al.domain.reindex(d_.tip).values; ph_=al.phylum.reindex(d_.tip).values
    for lab,mk in (('bacteria',dm=='Bacteria'),('Pseudomonadota',ph_=='Pseudomonadota'),('>2 Mb',d_.bp.values>2e6)):
        dd=d_[mk]; o,_,n,_=screen(dd.y_arr.values.astype(float),covs(dd.bp.values,dd.gcf.values),M_[mk][:,sel6],list(dd.tip),minn=60); print(nm,lab,n,[(genes_[sel6[i]],round(2**x.b,2),round(x.p,4)) for i,x in o.iterrows()])

# ---- Test whether DNA exchange pathways hold in larger genomes
GON={}
for l in open(N+'/goterm/names.txt'): i,n=l.rstrip('\n').split('\t',1); GON.setdefault(n,i)
n_p,cnt=pg; W=['DNA-mediated transformation','DNA recombination','DNA transposition','DNA integration','DNA restriction-modification system']; gid=[GON[w] for w in W]; Mg=np.zeros((len(names),len(W)))
P2={i:c for i,c in cnt.items()}
for i,nm in enumerate(names):
    k=pid.get(nm); 
    if k in P2 and n_p[k]>=3:
        for j,g in enumerate(gid): Mg[i,j]=P2[k].get(g,0)>=.5*n_p[k]
print(Mg.sum(0),[names[i] for i in np.flatnonzero(Mg[:,0])][:25])
CF=(XF>0).astype(float)@Mg; CN=(XN>0).astype(float)@Mg
for nm,d_,C_,nf_ in (('finished',dF,CF,None),('new',dN,CN,None)):
    for lab,mk in (('all',np.ones(len(d_),bool)),('>2 Mb',d_.bp.values>2e6),('bacteria >2 Mb',(d_.bp.values>2e6)&(al.domain.reindex(d_.tip).values=='Bacteria'))):
        dd=d_[mk]; X=np.log2(1+C_[dd.i.values]); o,_,n,_=screen(dd.y_arr.values.astype(float),covs(dd.bp.values,dd.gcf.values,np.log2(dd.nf.values)),X/X.std(0),list(dd.tip),minn=-1e9 if False else 1) if False else (None,)*4
        T=SL.Tree(list(dd.tip)); out=[]
        for j in range(len(W)):
            x=X[:,j]/X[:,j].std(); r=SL.gls(T,dd.y_arr.values.astype(float),np.column_stack([x,covs(dd.bp.values,dd.gcf.values,np.log2(dd.nf.values))]),list(dd.tip),grid=[.8,.9,.95,.98]); out.append((W[j][:22],round(2**(r['b'][0]),3),round(max(r['p0'][0],r['p'][0]),4)))
        print(nm,lab,len(dd),out)
