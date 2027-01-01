# Repeats in 43 pathways, position from origin to terminus, and strand (Supplementary Figs. 15, 16 and 22 to 24)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Reload saved tables and link gene names to Gene Ontology processes

import os,sys,re,json,time,glob,pickle,shutil,subprocess,collections,gc,importlib,numpy as np,pandas as pd
from scipy import stats,sparse
W0=STR_WORK; N=W0+'/.cache/ncbi'; sys.path.insert(0,N+'/src'); os.chdir(STR_WORK+'/results')
print(os.listdir(N+'/goterm')[:10],[os.path.getsize(N+'/goterm/'+f) for f in os.listdir(N+'/goterm')[:10]]); 
for f in os.listdir(N+'/goterm')[:3]: print(f,open(N+'/goterm/'+f,errors='ignore').read(600))
a=pd.read_csv('supplement/Table_S18a_processes_arrays.csv'); print(a.shape,a.columns.tolist()); print(a.head(3).to_string()); b=pd.read_csv('supplement/Table_S21b_repeats_in_processes.csv'); print(b.shape,b.columns.tolist()); print(b.head(3).to_string())
t0=time.time(); npz=np.load(N+'/panelgenes.npz'); GT=npz['GT']; HT=npz['HT']; plist=npz['pl'].tolist(); panel=npz['panel'].tolist(); print(GT.shape,HT.shape,len(plist),round(time.time()-t0)); print(subprocess.run('free -g | sed -n 2p; ls -la '+STR_WORK+'/results '+STR_WORK+'/results/ncomms',shell=True,capture_output=True,text=True).stdout)


# ---- Learn which Gene Ontology processes each annotated product carries and define pathway groups

GON={}
for l in open(N+'/goterm/names.txt'): i,n=l.rstrip('\n').split('\t',1); GON.setdefault(i,n)
pid={p:i for i,p in enumerate(plist)}; rng=np.random.default_rng(1); f_=N+'/prodgo.pkl'
if not os.path.exists(f_):
    n_p=np.zeros(len(plist)); cnt=collections.defaultdict(collections.Counter); t0=time.time()
    for a in rng.permutation(panel)[:4500]:
        for c in pickle.load(open(f'{N}/gp/{a}.pk','rb'))[1]:
            if c[4] is None: continue
            i=pid.get(c[4]); 
            if i is None: continue
            n_p[i]+=1
            if c[6][0]:
                for w in c[6][0].split(','): cnt[i][w[3:]]+=1
    pickle.dump((n_p,dict(cnt)),open(f_,'wb')); print(round(time.time()-t0))
n_p,cnt=pickle.load(open(f_,'rb')); P2G={i:[g for g,k in c.items() if k>=.5*n_p[i] and g in GON] for i,c in cnt.items()}; P2G={i:g for i,g in P2G.items() if g}
fc=np.bincount(GT[:,5][GT[:,5]>=0],minlength=len(plist)); has=np.zeros(len(plist),bool); has[list(P2G)]=True; print('products with process',has.sum(),'share of genes',fc[has].sum()/fc.sum()); gc_=collections.Counter()
for i,g in P2G.items():
    for x in g: gc_[x]+=fc[i]
print(len(gc_)); print('; '.join(f'{GON[g]} {k//1000}k' for g,k in gc_.most_common(230)))


# ---- Compute repeats by pathway for every repeat type in 11,900 genomes

open(N+'/src/pathways.py','w').write(r'''# broad pathways built from Gene Ontology process names; a gene can belong to several
import re
PATH=[('DNA restriction and modification',r'restriction-modification|^DNA modification$|DNA methylation'),
('Lipopolysaccharide and O antigen',r'lipopolysaccharide|O antigen|lipid A biosyn|lipooligosacch|dTDP-rhamnose'),
('Capsule and exopolysaccharide',r'^polysaccharide biosyn|capsule|exopolysacch|extracellular polysacch|cellulose biosyn|teichoic'),
('Pilus assembly',r'pilus'),('Cell adhesion',r'adhesion'),
('Flagellum assembly and motility',r'flagell'),('Chemotaxis',r'chemotaxis'),
('Type II secretion',r'type II secretion'),('Type III secretion',r'type III secretion'),('Type VI secretion',r'type VI secretion'),
('Two-component signaling',r'phosphorelay'),('Transcription regulation',r'^(negative |positive )?regulation of DNA-templated transcription$'),
('Sec and Tat export',r'Sec complex|Tat complex|protein targeting|signal peptide|intracellular protein transport|protein insertion into membrane'),
('Iron and siderophore uptake',r'siderophore|iron ion transport|heme transport'),
('Peptidoglycan synthesis',r'peptidoglycan biosyn|peptidoglycan-protein|cell wall (organ|assembly)|regulation of cell shape'),
('Cell division',r'cell division|cytokinesis|septum'),('Sporulation and germination',r'sporul|spore'),
('DNA replication',r'DNA replication|DNA topological'),('Chromosome segregation',r'chromosome (segreg|condens|organ)'),
('DNA repair',r'DNA repair|excision repair|SOS|mismatch repair|double-strand break|interstrand'),('DNA recombination',r'DNA recombination'),
('Transposition and integration',r'transposition|DNA integration'),('CRISPR and phage defense',r'CRISPR|defense response'),('Virus-related',r'viral|virion|virus'),
('Translation',r'^translation|translational|aminoacylation'),('Ribosome and rRNA',r'ribosom|rRNA'),('tRNA modification',r'tRNA (modif|process|thio|threon|wobble)|queuosine|pseudouridine'),
('Protein folding and stress',r'folding|response to heat|protein repair'),('Proteolysis',r'proteolysis'),
('Glycolysis and gluconeogenesis',r'glycoly|gluconeo'),('TCA cycle',r'tricarboxylic|glyoxylate cycle'),('Respiration and ATP synthesis',r'electron transport|ATP synthesis|respirat|cytochrome complex|proton transmembrane'),
('Amino acid synthesis',r'(histidine|tryptophan|lysine|leucine|arginine|methionine|proline|threonine|serine|cysteine|glutam\w+|isoleucine|valine|ornithine|chorismate|aromatic amino acid|branched-chain amino acid|amino acid|asparagine|phenylalanine|tyrosine|glycine) biosyn'),
('Nucleotide synthesis',r'(IMP|purine|pyrimidine|UMP|GMP|AMP|CTP|nucleotide|nucleobase|nucleoside|deoxyribonucleotide)\S*( \S+)? biosyn|nucleoside diphosphate'),
('Cofactor and vitamin synthesis',r'(cobalamin|thiamine|NAD|molybdopterin\S*|cofactor|folate|folic\S*( compound)?|coenzyme A|pyridoxine|biotin|riboflavin|ubiquinone|menaquinone|heme|porphyrin\S*( compound)?|tetrapyrrole|pantothenate|siroheme|lipoate|tetrahydrofolate|iron-sulfur cluster)( \S+)? (biosyn|assembly)|iron-sulfur cluster assembly'),
('Fatty acid and lipid synthesis',r'(fatty acid|phospholipid|lipid|isoprenoid|carotenoid|terpenoid|cardiolipin) biosyn'),
('Antibiotic and secondary metabolites',r'antibiotic biosyn|secondary metabol|polyketide|nonribosomal|toxin biosyn|siderophore biosyn'),
('Carbohydrate uptake and use',r'carbohydrate (trans|metab|catab)|phosphotransferase system|galactose|polysaccharide catab|glycogen'),
('Amino acid uptake',r'amino acid transport|peptide transport|methionine transmembrane'),('Metal and ion transport',r'(metal|sodium|potassium|phosphate|magnesium|molybdate|zinc|copper|cation)\S*( ion)?( transmembrane)? transport'),
('Drug and stress resistance',r'antibiotic$|xenobiotic|oxidative stress|arsenic|detox|toxic|superoxide'),('Aromatic and other catabolism',r'(phenylacetate|aromatic|phenylalanine|tyrosine|arginine|histidine|lipid|fatty acid\S*|urea|amino acid) (catab|beta-ox|metabolic process$)'),
('Nitrogen and sulfur assimilation',r'nitrogen (fix|util)|nitrate|sulfate|ammoni|denitrif')]
RX=[(n,re.compile(r)) for n,r in PATH]
def groups(go): return [i for i,(n,r) in enumerate(RX) if r.search(go)]
''')
import pathways; importlib.reload(pathways); PN=[n for n,_ in pathways.PATH]; nP=len(PN); G2P={g:pathways.groups(GON[g]) for g in gc_}; P2P={i:sorted({p for g in gs for p in G2P[g]}) for i,gs in P2G.items()}; P2P={i:v for i,v in P2P.items() if v}
nX=len(plist); MP=sparse.csr_matrix((np.ones(sum(map(len,P2P.values()))),([i for i,v in P2P.items() for _ in v],[p for v in P2P.values() for p in v])),shape=(nX,nP)); gl=[g for g,k in gc_.most_common() if k>=3000]; gx={g:j for j,g in enumerate(gl)}; MG=sparse.csr_matrix(([1.]*sum(sum(g in gx for g in v) for v in P2G.values()),([i for i,v in P2G.items() for g in v if g in gx],[gx[g] for v in P2G.values() for g in v if g in gx])),shape=(nX,len(gl)))
print(nP,len(gl),'genes in a pathway',fc[list(P2P)].sum()/fc.sum()); 
nG=len(panel); Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']; ordr=pd.factorize(Q.order.astype(str).values)[0]; no=ordr.max()+1; W=np.random.default_rng(3).multinomial(no,np.ones(no)/no,size=600)
fam=GT[:,5].astype(int); ln=(GT[:,3]-GT[:,2]).astype(float); m=fam>=0; codg=np.bincount(GT[:,0],weights=ln,minlength=nG); BPp=sparse.csr_matrix((ln[m],(GT[m,0],fam[m])),shape=(nG,nX)); bpP=np.asarray((BPp@MP).todense()); bpG=np.asarray((BPp@MG).todense())
HC='gi ri st ln k cp c where fam gs ge gstr ufam ustr udist dfam dstr ddist base'.split(); ing=(HT[:,7]==1); H1=HT[ing]; RC=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit']; TY=RC+['array']
def enrich(M,bpM,cap=20):
    out={}
    for r,l in enumerate(TY):
        q=H1[H1[:,6]==r] if r<6 else H1[(H1[:,4]>=5)&(H1[:,5]>=4)]; tot=np.bincount(q[:,0],minlength=nG).astype(float); f=q[:,8]; mm=f>=0; O=np.asarray((sparse.csr_matrix((np.ones(mm.sum()),(q[mm,0],f[mm])),shape=(nG,nX))@M).todense()); E=tot[:,None]*bpM/np.maximum(codg,1)[:,None]; w=np.minimum(1,cap/np.maximum(tot,1))[:,None]
        A=np.zeros((no,M.shape[1]));B=np.zeros((no,M.shape[1])); np.add.at(A,ordr,O*w); np.add.at(B,ordr,E*w); R=(W@A+.25)/(W@B+.25); r0=A.sum(0)/np.maximum(B.sum(0),1e-9); se=np.log(R).std(0); out[l]=pd.DataFrame(dict(obs=O.sum(0).astype(int),exp=E.sum(0),ratio=r0,lo=np.percentile(R,2.5,axis=0),hi=np.percentile(R,97.5,axis=0),z=np.log(np.maximum((A.sum(0)+.25)/(B.sum(0)+.25),1e-9))/se,genomes=(O>0).sum(0)))
    return out
def bh(p): p=np.asarray(p); o=np.argsort(p); q=np.empty(len(p)); q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; return np.minimum(q,1)
def stack(E,names): x=pd.concat([d.assign(repeat=l,name=names) for l,d in E.items()],ignore_index=True); x['p']=2*stats.norm.sf(abs(x.z)); ok=x.exp>=10; x['q']=np.nan; x.loc[ok,'q']=bh(x.p[ok]); return x
EP=stack(enrich(MP,bpP),PN); EG=stack(enrich(MG,bpG),[GON[g] for g in gl]); pickle.dump((EP,EG),open(N+'/path1.pkl','wb')); print(EP.pivot(index='name',columns='repeat',values='ratio')[TY].reindex(PN).round(2).to_string()); print('GO: tests',EG.q.notna().sum(),'enriched',((EG.q<.05)&(EG.ratio>1)).groupby(EG['repeat']).sum().to_dict(),'depleted',((EG.q<.05)&(EG.ratio<1)).groupby(EG['repeat']).sum().to_dict())


# ---- Place pathways and repeats on the origin–terminus axis with strand, and test pathway enrichment at equal position

import oriter, agglib as AG
Xp,Sp,PS,GRW,VP,vp,BS,H2,CV=pickle.load(open(N+'/position.pkl','rb')); Xo=Xp[Xp.ok].reset_index(drop=True); print(len(Xo))
gs_=np.searchsorted(GT[:,0],np.arange(nG+1)); hs=np.searchsorted(HT[:,0],np.arange(nG+1)); rep_ri=np.full(nG,-1); 
import pickle as pk
g_d=[];g_ix=[];g_co=[];h_ix=[];h_d=[];h_co=[]; NBp=10; K=len(Xo); BB=np.zeros((K,NBp)); CO_bp=np.zeros((K,NBp,2)); 
for j,x in enumerate(Xo.itertuples()):
    gi=int(x.gi); reg=pk.load(open(f'{N}/gp/{panel[gi]}.pk','rb'))[0]; ri=[i for i,r in enumerate(reg) if r[3]=='chromosome' and r[2] and r[1]==x.L][0] if any(r[1]==x.L for r in reg) else max((r[1],i) for i,r in enumerate(reg) if r[3]=='chromosome')[1]
    ix=np.arange(gs_[gi],gs_[gi+1]); ix=ix[GT[ix,1]==ri]; d,rt=oriter.coord((GT[ix,2]+GT[ix,3])/2,x.ori,x.ter,x.L); g_ix.append(ix); g_d.append(d); g_co.append((GT[ix,4]==1)==rt); hx=np.arange(hs[gi],hs[gi+1]); hx=hx[HT[hx,1]==ri]; d,rt=oriter.coord(HT[hx,2]+HT[hx,3]/2,x.ori,x.ter,x.L); h_ix.append(hx); h_d.append(d); h_co.append(np.where(HT[hx,11]>=0,(HT[hx,11]==1)==rt,-1))
gj=np.repeat(np.arange(K),[len(i) for i in g_ix]); gix=np.concatenate(g_ix); gd=np.concatenate(g_d); gco=np.concatenate(g_co); hj=np.repeat(np.arange(K),[len(i) for i in h_ix]); hix=np.concatenate(h_ix); hd=np.concatenate(h_d); hco=np.concatenate(h_co).astype(int)
gb=np.minimum((gd*NBp).astype(int),NBp-1); hb=np.minimum((hd*NBp).astype(int),NBp-1); gl_=ln[gix]; gf=fam[gix]; H=HT[hix]; ocl,_=pd.factorize(Xo.order); nk=ocl.max()+1; WK=np.random.default_rng(5).multinomial(nk,np.ones(nk)/nk,size=600)
def ratio(O,E,cap=None,f=None):  # sums over chromosomes, bootstrap over orders
    A=np.zeros((nk,)+O.shape[1:]);B=np.zeros((nk,)+O.shape[1:]); np.add.at(A,ocl,O); np.add.at(B,ocl,E); return A,B
# pathway position: late over early third, mean position and share on the leading strand
Lb=np.where(gb<3,0,np.where(gb>=7,2,1)); cell=lambda M,sel,wt: np.asarray((sparse.csr_matrix((wt[sel],(gj[sel],gf[sel])),shape=(K,nX))@M).todense())
okf=gf>=0; one=np.ones(len(gj)); out=[]
tot=np.stack([np.bincount(gj[Lb==b],weights=gl_[Lb==b],minlength=K) for b in (0,1,2)],1)
def late(M,names):
    c0=cell(M,okf&(Lb==0),one);c2=cell(M,okf&(Lb==2),one);c=cell(M,okf,one); cl_=cell(M,okf&gco,one); bp0=np.array([Xo.L*.3]).T; e=(c0+c2)/2; A0,_=ratio(c0,c0);A2,_=ratio(c2,c2); w=1; r=A2.sum(0)/A0.sum(0); R=(WK@A2+.5)/(WK@A0+.5); C1,_=ratio(cl_,cl_);C,_=ratio(c,c); bg=np.bincount(ocl[gj[okf&gco]],minlength=nk).sum()/okf.sum(); s=C1.sum(0)/C.sum(0); Rs=(WK@C1)/(WK@C)
    se=np.log(R).std(0); return pd.DataFrame(dict(name=names,genes=c.sum(0).astype(int),species=(c>0).sum(0),late_early=r,lo=np.percentile(R,2.5,axis=0),hi=np.percentile(R,97.5,axis=0),p=2*stats.norm.sf(abs(np.log(r)/se)),leading=s,l_lo=np.percentile(Rs,2.5,axis=0),l_hi=np.percentile(Rs,97.5,axis=0)))
LP=late(MP,PN); LG=late(MG,[GON[g] for g in gl]); allr=(okf&(Lb==2)).sum()/(okf&(Lb==0)).sum(); print('all genes late/early',round(allr,3),'leading share',gco[okf].mean().round(3)); LP['q']=bh(LP.p); LG=LG[LG.genes>=1000].copy(); LG['q']=bh(LG.p); print(LP.sort_values('late_early')[['name','genes','late_early','lo','hi','q','leading']].round(2).to_string())
u=LG[LG.q<.05].sort_values('late_early'); print(len(LG),len(u)); print('early','; '.join(f'{n} {r:.2f}' for n,r in zip(u.name[:14],u.late_early[:14]))); print('late','; '.join(f'{n} {r:.2f}' for n,r in zip(u.name[-14:],u.late_early[-14:])))


# ---- Compare repeats on leading and lagging strands, adjust pathway enrichment for position, and look for pathways whose repeats depend on position

def boot(o,e,cap=20):  # o,e: chromosome x column; weights cap, bootstrap over orders
    t=o.sum(1); w=np.minimum(1,cap/np.maximum(t,1))[:,None]; A=np.zeros((nk,o.shape[1]));B=np.zeros((nk,o.shape[1])); np.add.at(A,ocl,o*w); np.add.at(B,ocl,e*w); return A,B
def tsel(l): return (H[:,6]==TY.index(l)) if l!='array' else (H[:,4]>=5)&(H[:,5]>=4)
TY2=TY+['frame-shifting']; FSH=np.isin(H[:,6],(0,1,2,4)); sel=lambda l:FSH if l=='frame-shifting' else tsel(l)
inG=H[:,7]==1; hf=H[:,8].astype(int); rows=[]; codj=np.bincount(gj,weights=gl_,minlength=K); cos=np.stack([np.bincount(gj[gco==v],weights=gl_[gco==v],minlength=K) for v in (False,True)],1)
# product-family rate of each repeat type over the whole panel, to allow for gene content
bpX=np.bincount(fam[m],weights=ln[m],minlength=nX)
for l in TY2:
    q=sel(l)&inG&(hco>=0); o=np.zeros((K,2)); np.add.at(o,(hj[q],hco[q]),1); e=o.sum(1,keepdims=True)*cos/np.maximum(cos.sum(1),1)[:,None]; A,B=boot(o,e); r=(A.sum(0)/B.sum(0)); R=(WK@A)/(WK@B); rr=R[:,0]/R[:,1]
    # same, holding product family fixed: expected from the family's own rate
    H1s=(np.isin(H1[:,6],(0,1,2,4)) if l=='frame-shifting' else (H1[:,6]==TY.index(l) if l!='array' else (H1[:,4]>=5)&(H1[:,5]>=4))); cx=np.bincount(H1[H1s][:,8][H1[H1s][:,8]>=0],minlength=nX); rx=np.where(bpX>2e5,cx/np.maximum(bpX,1),cx.sum()/bpX.sum()); ge=np.where(gf>=0,rx[np.maximum(gf,0)],cx.sum()/bpX.sum())*gl_; ef=np.stack([np.bincount(gj[gco==v],weights=ge[gco==v],minlength=K) for v in (False,True)],1); ef=ef*(o.sum(1)/np.maximum(ef.sum(1),1e-9))[:,None]; A2,B2=boot(o,ef); R2=(WK@A2)/(WK@B2); r2=A2.sum(0)/B2.sum(0); rr2=R2[:,0]/R2[:,1]
    # late over early third inside genes, raw and with gene content held fixed
    hl=np.where(hb<3,0,np.where(hb>=7,1,-1)); q=sel(l)&inG&(hl>=0); ol=np.zeros((K,2)); np.add.at(ol,(hj[q],hl[q]),1); gls=np.where(gb<3,0,np.where(gb>=7,1,-1)); mk=lambda wt: np.stack([np.bincount(gj[gls==v],weights=wt[gls==v],minlength=K) for v in (0,1)],1); res=[]
    for wt in (gl_,ge): e=mk(wt); e=e*(ol.sum(1)/np.maximum(e.sum(1),1e-9))[:,None]; A3,B3=boot(ol,e); R3=(WK@A3)/(WK@B3); x=R3[:,1]/R3[:,0]; r3=A3.sum(0)/B3.sum(0); res+=[r3[1]/r3[0],*np.percentile(x,[2.5,97.5])]
    rows.append((l,int(o.sum()),r[0]/r[1],*np.percentile(rr,[2.5,97.5]),r2[0]/r2[1],*np.percentile(rr2,[2.5,97.5]),*res))
ST=pd.DataFrame(rows,columns='repeat n lag_lead lo hi lag_lead_fam lo_f hi_f late_early le_lo le_hi late_early_fam lf_lo lf_hi'.split()); print(ST.round(2).to_string())
# G runs against C runs on the leading strand, relative to base composition
T=Sp['Cg'] if 'Cg' in Sp else None; ogk=Sp['og'][Xp.ok.values].sum(1); cg=T[Xp.ok.values].sum(1); print('G/C tracts with G on leading strand',ogk[:,1].sum()/ogk.sum(),'G share of G+C on leading',(cg[:,1].sum()/cg.sum()).round(3)); eg=np.stack([cg[:,0]**8,cg[:,1]**8],1); eg=eg/eg.sum(1,keepdims=True)*ogk.sum(1,keepdims=True); A,B=boot(ogk,eg); R=(WK@A)/(WK@B); r=A.sum(0)/B.sum(0); print('G over C on leading, relative to composition',(r[1]/r[0]).round(3),np.percentile(R[:,1]/R[:,0],[2.5,97.5]).round(3))
# pathway enrichment on these chromosomes: plain and with position tenth and strand held fixed
bs=gb*2+gco; hs2=hb*2+hco; PA=[]
for l in ('G/C tract','frame-shifting','6 or 9 bp unit','array'):
    q=sel(l)&inG&(hf>=0)&(hco>=0); O=np.asarray((sparse.csr_matrix((np.ones(q.sum()),(hj[q],hf[q])),shape=(K,nX))@MP).todense()); tt=np.bincount(hj[sel(l)&inG],minlength=K); E0=tt[:,None]*cell(MP,okf,gl_)/np.maximum(codj,1)[:,None]; E1=np.zeros_like(E0)
    for b in range(20): s=okf&(bs==b); c_=np.bincount(gj[bs==b],weights=gl_[bs==b],minlength=K); t_=np.bincount(hj[sel(l)&inG&(hs2==b)],minlength=K); E1+=t_[:,None]*cell(MP,s,gl_)/np.maximum(c_,1)[:,None]
    w=np.minimum(1,20/np.maximum(tt,1))[:,None]; a=[(X*w).sum(0) for X in (O,E0,E1)]; PA.append(pd.DataFrame(dict(repeat=l,name=PN,plain=a[0]/a[1],adjusted=a[0]/a[2],obs=O.sum(0).astype(int),exp=E0.sum(0))))
PA=pd.concat(PA); x=PA[PA.exp>=10]; print('plain vs adjusted: r of logs',{l:round(np.corrcoef(np.log(g.plain+.01),np.log(g.adjusted+.01))[0,1],4) for l,g in x.groupby('repeat')},'largest change',(np.abs(np.log(x.adjusted/x.plain)).replace(np.inf,np.nan)).max().round(3))
# within a pathway: repeat rate late over early
WI=[]
for l in ('G/C tract','frame-shifting','6 or 9 bp unit'):
    for p in range(nP):
        ig=np.asarray(MP[:,p].todense()).ravel()>0; q=sel(l)&inG&(hf>=0); q&=ig[np.maximum(hf,0)]&(hl>=0); o=np.zeros((K,2)); np.add.at(o,(hj[q],hl[q]),1); s=okf&ig[np.maximum(gf,0)]&(gls>=0); e=np.stack([np.bincount(gj[s&(gls==v)],weights=gl_[s&(gls==v)],minlength=K) for v in (0,1)],1); al=np.zeros((K,2)); qa=sel(l)&inG&(hl>=0); np.add.at(al,(hj[qa],hl[qa]),1); cb=mk(gl_); e=al/np.maximum(cb,1)*e; A,B=boot(o,e,50); r=(A.sum(0)+.5)/(B.sum(0)+.5); R=(WK@A+.5)/(WK@B+.5); lr=np.log(R[:,1]/R[:,0]); WI.append((l,PN[p],int(o.sum()),r[1]/r[0],*np.exp(np.percentile(lr,[2.5,97.5])),2*stats.norm.sf(abs(np.log(r[1]/r[0])/lr.std()))))
WI=pd.DataFrame(WI,columns='repeat name n ratio lo hi p'.split()); k=WI.n>=30; WI['q']=np.nan; WI.loc[k,'q']=bh(WI.p[k]); print(k.sum(),(WI.q<.05).sum()); print(WI[WI.q<.05].round(3).to_string())
pickle.dump((LP,LG,ST,PA,WI),open(N+'/path2.pkl','wb'))


# ---- Relate pathway content to the number and length of arrays in finished genomes and new species

import strlib as SL
I=pickle.load(open(N+'/integ.pkl','rb')); AL=I['AL']; V=I['V']; V=V.loc[:,~V.columns.duplicated()]; FT=pd.read_pickle(N+'/FT.pkl'); SC=pd.read_pickle(N+'/SC.pkl'); SL.ordlab=AL.set_index('tip')[['order','class','phylum']]; SL.ordlab=SL.ordlab[~SL.ordlab.index.duplicated()]
def covs(b,g): l=np.log2(b); g=(g-g.mean())/g.std(); return np.column_stack([(l-l.mean())/l.std(),g,g**2])
def screen(y,cov,X,tips):  # X dense; each column scaled to one standard deviation
    T=SL.Tree(tips); lam=SL.gls(T,y,cov,tips)['lam']; C,_=T.pic(np.column_stack([y,cov]),lam); q,_=np.linalg.qr(C[:,1:]); yr=C[:,0]-q@(q.T@C[:,0]); cl=SL.clusters(T,tips); ng=cl.max()+1; S_=sparse.csr_matrix((np.ones(len(cl)),(cl,np.arange(len(cl))))); df=len(y)-2-cov.shape[1]; P,_=T.pic(X/X.std(0),lam); P-=q@(q.T@P); xx=(P**2).sum(0); b=P.T@yr/xx; R=yr[:,None]-P*b; se=np.sqrt((R**2).sum(0)/df/xx); cr=np.sqrt((np.asarray(S_@(P*R))**2).sum(0)*ng/(ng-1))/xx; s=np.maximum(se,cr); return b,s,2*stats.t.sf(abs(b/s),min(df,ng-1))
# distinct annotated families per process or pathway present in each genome, same measure in both sets
nm=SC.name.values; loc=np.array([pid.get(x,-1) for x in nm]); keep=loc>=0; Mp2=sparse.csr_matrix(MP[np.maximum(loc,0)].multiply(keep[:,None])); Mg2=sparse.csr_matrix(MG[np.maximum(loc,0)].multiply(keep[:,None])); inv=np.full(nX,-1); inv[loc[keep]]=np.flatnonzero(keep); k=inv[np.maximum(fam,0)]; mm=(fam>=0)&(k>=0); XF=sparse.csr_matrix((np.ones(mm.sum(),np.float32),(GT[mm,0],k[mm])),shape=(nG,len(SC))); XF.data[:]=1; z=np.load(N+'/XN.npz'); XN=sparse.csr_matrix((np.ones(len(z['r']),np.float32),(z['r'],z['c'])),shape=(len(z['an']),len(SC))); anN=pd.Series(range(len(z['an'])),z['an'])
ok=lambda d:d[d.tip.isin(SL.tipi)&d.tip.isin(SL.ordlab.index)].drop_duplicates('tip')
Fa=Q[['tip','bp','gcf']].copy(); Fa['arr']=FT.arr.reindex(Q.index); Fa['arr6']=FT.arr6.reindex(Q.index); Fa['row']=range(nG); Fa=ok(Fa); iso=set(AL.tip[AL.layer=='Isolate draft']); Na=pd.DataFrame(dict(tip=V.tip,bp=V.genome_size/(V.checkm2_completeness/100),gcf=V.gc_percentage/100,arr=V.arr,arr6=V.arr6,arr_c=V.arr_c)); Na['row']=anN.reindex(V.index.astype(str)).values; Na=ok(Na[Na.row.notna()&Na.tip.isin(iso)]); print(len(Fa),len(Na))
def both(M,names):
    out=[]
    for oc in ('number','units'):
        res=[]
        for d,X in ((Fa,XF),(Na,XN)):
            y=np.log2((d.arr if d is Fa else d.arr_c).values.astype(float)+.5) if oc=='number' else None
            if oc=='units': d=d[d.arr>=5]; y=np.log2((d.arr6.values+.5)/(d.arr.values-d.arr6.values+.5)).astype(float)
            G=np.log2(1+np.asarray((X[d.row.values.astype(int)]@M).todense()).astype(float)); u=(G>0).mean(0); u=(G.std(0)>.05)&((G>0).sum(0)>=120); b=np.full(G.shape[1],np.nan);s=b.copy();p=b.copy(); b[u],s[u],p[u]=screen(y,covs(d.bp.values,d.gcf.values),G[:,u],list(d.tip)); res.append((b,s,p))
        J=pd.DataFrame(dict(outcome=oc,name=names,b=res[0][0],se=res[0][1],p=res[0][2],b_new=res[1][0],se_new=res[1][1],p_new=res[1][2])).dropna(); w1,w2=1/J.se**2,1/J.se_new**2; J['bc']=(J.b*w1+J.b_new*w2)/(w1+w2); J['sec']=(w1+w2)**-.5; zc=J.bc/J.sec; g=max(np.median(zc**2)/.4549,1); J['infl']=g; J['qc']=bh(2*stats.norm.sf(abs(zc)/np.sqrt(g))); J['passes']=(J.qc<.05)&(J.p<.05)&(J.p_new<.05)&(np.sign(J.b)==np.sign(J.b_new)); out.append(J)
    return pd.concat(out)
CP=both(Mp2,PN); CG_=both(Mg2,[GON[g] for g in gl]); pickle.dump((CP,CG_),open(N+'/path3.pkl','wb'))
for nm_,J in (('pathways',CP),('GO',CG_)): print(nm_,J.groupby('outcome').agg(tested=('name','size'),passes=('passes','sum'),infl=('infl','first')).round(2).to_string())
print(CP[CP.passes].sort_values(['outcome','bc'])[['outcome','name','b','p','b_new','p_new','qc']].round(4).to_string()); print(CG_[CG_.passes].sort_values(['outcome','bc'])[['outcome','name','b','p','b_new','p_new','qc']].round(4).to_string())


# ---- Repeat the pathway-content test with the total number of annotated families held fixed, and compare the two sets

for nm_,J in (('pathways',CP),('GO',CG_)):
    for oc,g in J.groupby('outcome'): s=(np.sign(g.b)==np.sign(g.b_new)); print(nm_,oc,'rho',round(stats.spearmanr(g.b/g.se,g.b_new/g.se_new)[0],2),'same sign',round(s.mean(),2),'both p<.05 same sign',(s&(g.p<.05)&(g.p_new<.05)).sum(),'of',len(g))
def both2(M,names,extra=True,nsim=0):
    out=[]; 
    for oc in ('number','units'):
        res=[]
        for d,X in ((Fa,XF),(Na,XN)):
            if oc=='units': d=d[d.arr>=5]; y=np.log2((d.arr6.values+.5)/(d.arr.values-d.arr6.values+.5)).astype(float)
            else: y=np.log2((d.arr if d is Fa else d.arr_c).values.astype(float)+.5)
            Xr=X[d.row.values.astype(int)]; tf=np.log2(np.asarray(Xr.sum(1)).ravel()); cv=np.column_stack([covs(d.bp.values,d.gcf.values),(tf-tf.mean())/tf.std()]); G=np.log2(1+np.asarray((Xr@M).todense()).astype(float)); u=(G.std(0)>.05)&((G>0).sum(0)>=120); b=np.full(G.shape[1],np.nan);s=b.copy();p=b.copy(); b[u],s[u],p[u]=screen(y,cv,G[:,u],list(d.tip)); res.append((b,s,p))
        J=pd.DataFrame(dict(outcome=oc,name=names,b=res[0][0],se=res[0][1],p=res[0][2],b_new=res[1][0],se_new=res[1][1],p_new=res[1][2])).dropna(); w1,w2=1/J.se**2,1/J.se_new**2; J['bc']=(J.b*w1+J.b_new*w2)/(w1+w2); J['sec']=(w1+w2)**-.5; zc=J.bc/J.sec; g=max(np.median(zc**2)/.4549,1); J['infl']=g; J['pc']=2*stats.norm.sf(abs(zc)); J['q']=bh(J.pc); J['qc']=bh(2*stats.norm.sf(abs(zc)/np.sqrt(g))); sg=(J.p<.05)&(J.p_new<.05)&(np.sign(J.b)==np.sign(J.b_new)); J['replicated']=(J.q<.05)&sg; J['passes']=(J.qc<.05)&sg; out.append(J)
    return pd.concat(out)
CP2=both2(Mp2,PN); CG2=both2(Mg2,[GON[g] for g in gl])
for nm_,J in (('pathways',CP2),('GO',CG2)): print(nm_,J.groupby('outcome').agg(tested=('name','size'),repl=('replicated','sum'),passes=('passes','sum'),infl=('infl','first')).round(2).to_string()); print({oc:round(stats.spearmanr(g.b/g.se,g.b_new/g.se_new)[0],2) for oc,g in J.groupby('outcome')})
print(CP2[CP2.replicated].sort_values(['outcome','bc'])[['outcome','name','b','p','b_new','p_new','qc']].round(4).to_string()); print(CG2[CG2.passes].sort_values(['outcome','bc'])[['outcome','name','b','b_new','qc']].round(4).to_string())
# false positives of the pathway test with simulated outcomes that follow the tree
d=Fa; T=SL.Tree(list(d.tip)); par,bl=T.par,T.bl; rng=np.random.default_rng(8); lam=.95; Xr=XF[d.row.values.astype(int)]; tf=np.log2(np.asarray(Xr.sum(1)).ravel()); cv=np.column_stack([covs(d.bp.values,d.gcf.values),(tf-tf.mean())/tf.std()]); G=np.log2(1+np.asarray((Xr@Mp2).todense()).astype(float)); u=G.std(0)>.05; fp=[]
for r in range(12):
    v=np.zeros(T.m)
    for i in range(T.m-2,-1,-1): v[i]=v[par[i]]+rng.normal()*np.sqrt(bl[i]*lam)
    y=np.empty(T.n); tp=T.tip>=0; y[T.tip[tp]]=v[tp]; y+=rng.normal(size=T.n)*np.sqrt(1-lam); b,s,p=screen(y,cv,G[:,u],list(d.tip)); fp.append((p<.05).mean())
print('simulated false positives',np.round(np.mean(fp),3),np.round(fp,2))


# ---- Leave out genomes without gene annotation and rerun the pathway-content test

nf_=np.asarray(XF.sum(1)).ravel(); nn_=np.asarray(XN.sum(1)).ravel(); q=nf_[Fa.row.values.astype(int)]; q2=nn_[Na.row.values.astype(int)]; print('finished: no families',(q==0).sum(),'under 200',(q<200).sum(),'new',(q2==0).sum(),(q2<200).sum(),np.percentile(q,[0,1,5,50]),'has gp file',sum(os.path.exists(f'{N}/gp/{a}.pk') for a in panel))
FaA,NaA=Fa,Na; Fa=Fa[q>0]; Na=Na[q2>0]
CP2=both2(Mp2,PN); CG2=both2(Mg2,[GON[g] for g in gl])
for nm_,J in (('pathways',CP2),('GO',CG2)): print(nm_,J.groupby('outcome').agg(tested=('name','size'),repl=('replicated','sum'),passes=('passes','sum'),infl=('infl','first')).round(2).to_string()); print({oc:round(stats.spearmanr(g.b/g.se,g.b_new/g.se_new)[0],2) for oc,g in J.groupby('outcome')})
print(CP2[CP2.replicated].sort_values(['outcome','bc'])[['outcome','name','b','p','b_new','p_new','qc']].round(4).to_string()); print(CG2[CG2.passes].sort_values(['outcome','bc'])[['outcome','name','b','b_new','qc']].round(4).to_string())


# ---- Simulate the test's false-positive rate, and map variable repeats and pathways in the twelve species relative to the origin

T=SL.Tree(list(Fa.tip)); rng=np.random.default_rng(8); lam=.95; Xr=XF[Fa.row.values.astype(int)]; tf=np.log2(np.asarray(Xr.sum(1)).ravel()); cv=np.column_stack([covs(Fa.bp.values,Fa.gcf.values),(tf-tf.mean())/tf.std()]); G=np.log2(1+np.asarray((Xr@Mp2).todense()).astype(float)); u=G.std(0)>.05; fp=[]
for r in range(12):
    v=np.zeros(T.m); e=rng.normal(size=T.m)*np.sqrt(np.maximum(T.bl,0)*lam)
    for i in range(T.m-2,-1,-1): v[i]=v[T.par[i]]+e[i]
    y=np.empty(T.n); tp=T.tip>=0; y[T.tip[tp]]=v[tp]; y+=rng.normal(size=T.n)*np.sqrt(1-lam); fp.append((screen(y,cv,G[:,u],list(Fa.tip))[2]<.05).mean())
print('simulated false positives',np.mean(fp).round(3))
# twelve species: origin and terminus for every strain chromosome that carries a variable locus, from the panel genome of the species
DONE,MT,AO,CI_,MP_,ME=pickle.load(open(N+'/case/summary.pkl','rb')); CASES=list(DONE); print(CASES)
panel_of={'Burkholderia pseudomallei group':'Burkholderia mallei','Campylobacter jejuni':'Campylobacter_D jejuni'}; res=[]
for c in CASES:
    s=panel_of.get(c,c); a=Q.index[Q.spid==s]; x=Xp[Xp.asm.isin(a)]; print(c,list(a),x[['ok','arm','z','dna','L']].round(2).values.tolist(), 'variable tracts placed',int(vp[(vp.a.isin(a))]['var'].sum()) if len(a) else 0)


# ---- Fetch one reference strain per species to locate its origin, then map variable repeats and count them by pathway

CS=pd.read_pickle(N+'/case/CS.pkl'); os.makedirs(N+'/win12',exist_ok=True); REF={}
for c in CASES:
    a=pickle.load(open(f"{N}/case/an_{c.replace(' ','_')}.pk",'rb')); L_=a['L']; U=a['U']; v=set(L_[L_.alleles>1].key); n=U[U.key.isin(v)].groupby('gi').key.nunique(); d=pickle.load(open(f"{N}/case/out_{c.replace(' ','_')}.pk",'rb')); REF[c]=(d['asms'][n.idxmax()],int(n.idxmax()),int(n.max()),len(v))
b_=lambda p:(p.replace('ftp://','https://').rstrip('/'),p.rstrip('/').split('/')[-1]); ftp=dict(zip(CS.asm,CS.ftp)); json.dump([(a,'%s/%s_genomic.fna.gz'%b_(ftp[a])) for a,*_ in REF.values()],open(N+'/win12/list.json','w'))
print(subprocess.run([sys.executable,N+'/src/window.py',N+'/win12','2'],capture_output=True,text=True,timeout=300).stdout)
RCc={0:'A/T tract',1:'G/C tract',2:'2 or 4 bp unit',3:'3 bp unit',4:'5, 7 or 8 bp unit',5:'6 or 9 bp unit'}; MAPS=[];OT=[]
for c,(a,gi,n,nv) in REF.items():
    z=np.load(f'{N}/win12/{a}.npz'); L_=pickle.load(open(f"{N}/case/an_{c.replace(' ','_')}.pk",'rb')); U=L_['U']; L_=L_['L'].set_index('key'); sid=max((int(z[k]),k[4:]) for k in z.files if k.startswith('len_'))[1]; Ln=int(z['len_'+sid]); o,t,arm,lead,zz=oriter.skew(z[sid],Ln); d=pickle.load(open(f"{N}/case/out_{c.replace(' ','_')}.pk",'rb')); R=d['R']; ri=[r[0] for r in d['regs'][gi]].index(sid); dn=[R[i,2] for i in np.flatnonzero((R[:,0]==gi)&(R[:,1]==ri)) if d['gsym'][i]=='dnaA' or 'initiator protein DnaA' in d['prod'][i]]; dd=min(((dn[0]-o)%Ln),((o-dn[0])%Ln))/Ln if dn else np.nan
    q=U[(U.gi==gi)&(U.acc==sid)]; x=(q.st+q.ln/2).values; dist,rt=oriter.coord(x,o,t,Ln); m_=pd.DataFrame(dict(species=c,key=q.key.values,pos=x,d=dist,right=rt,c=q.c.values,ins=q.ins.values)); m_=m_.join(L_[['alleles','switch','top','prod','gene']],on='key'); m_['var']=m_.alleles>1; MAPS.append(m_); OT.append((c,a,sid,Ln,o,t,arm,zz,dd,len(m_),int(m_['var'].sum()),n,nv))
OT=pd.DataFrame(OT,columns='species assembly chromosome length origin terminus arm z dnaA_distance loci variable variable_in_genome variable_all'.split()); MAPS=pd.concat(MAPS,ignore_index=True); print(OT.round(2).to_string())
def lateE(df):  # share of loci that vary, late over early third, stratified by species and repeat class
    df=df.assign(b=np.minimum((df.d*10).astype(int),9)); df['e']=df.groupby(['species','c'])['var'].transform('mean'); g=df.groupby(['species','b'])[['var','e']].sum(); O=g['var'].unstack(0).fillna(0); E=g['e'].unstack(0).fillna(0); f=lambda s:(O[s].loc[7:].values.sum()/E[s].loc[7:].values.sum())/(O[s].loc[:2].values.sum()/E[s].loc[:2].values.sum()); sp=list(O.columns); rng=np.random.default_rng(1); b=[f(list(rng.choice(sp,len(sp)))) for _ in range(2000)]; return f(sp),*np.percentile(b,[2.5,97.5]),O,E
r=lateE(MAPS); print('variable share late/early',np.round(r[:3],2)); per=[]
for c in CASES:
    x=MAPS[MAPS.species==c]; k=x.d[x['var']]; per.append((c,len(k),stats.mannwhitneyu(k,x.d[~x['var']])[1],k.median(),x.d[~x['var']].median(),x.right[x['var']].mean()))
per=pd.DataFrame(per,columns='species variable p median_d_variable median_d_stable right'.split()); per['q']=bh(per.p); print(per.round(3).to_string())
sw=MAPS[MAPS.switch>=.8]; print('switched loci placed',len(sw),'late share',(sw.d>=.7).mean().round(2),'early',(sw.d<.3).mean().round(2))


# ---- Count variable repeats by pathway in the twelve species

cb=np.zeros((12,nP)); ob={k:np.zeros((12,nP)) for k in ('shift','inframe','switched')}; tb=np.zeros(12); ot_={k:np.zeros(12) for k in ob}
for i,c in enumerate(CASES):
    d=pickle.load(open(f"{N}/case/out_{c.replace(' ','_')}.pk",'rb')); R=d['R']; l=(R[:,3]-R[:,2]).astype(float); memo={}
    pp=[memo.setdefault(p,P2P.get(pid.get(p,-1),[])) for p in d['prod']]; tb[i]=l.sum()
    for v,x in zip(l,pp):
        for p in x: cb[i,p]+=v
    L_=DONE[c][0]; L_=L_[(L_.alleles>1)&(L_.ins>=.3)&(L_.top<.98)]
    for k,s in (('shift',L_[L_.k%3>0]),('inframe',L_[L_.k%3==0]),('switched',L_[L_.switch>=.8])):
        ot_[k][i]=len(s)
        for p in s['prod']:
            for g in P2P.get(pid.get(p,-1),[]): ob[k][i,g]+=1
w=np.random.default_rng(2).multinomial(12,np.ones(12)/12,size=4000); PC=[]
for k in ob: E=ot_[k][:,None]*cb/tb[:,None]; O=ob[k]; rr=(w@O+.25)/(w@E+.25); PC.append(pd.DataFrame(dict(kind=k,name=PN,obs=O.sum(0).astype(int),exp=E.sum(0),ratio=O.sum(0)/E.sum(0),lo=np.percentile(rr,2.5,axis=0),hi=np.percentile(rr,97.5,axis=0),species=(O>0).sum(0))))
PC=pd.concat(PC); print({k:int(v.sum()) for k,v in ot_.items()}); print(PC[(PC.exp>=2)|(PC.obs>=4)].sort_values(['kind','ratio'],ascending=[True,False]).groupby('kind').head(14).round(2).to_string())
pickle.dump((OT,MAPS,per,r,PC,CP2,CG2,EP,EG,LP,LG,ST,PA,WI),open(N+'/path4.pkl','wb')); print('late/early variable',np.round(r[:3],2)); print(per.round(3).to_string()); print(len(sw),(sw.d>=.7).mean(),(sw.d<.3).mean())


# ---- Check whether base composition explains the strand difference, using genomes whose sequence is on disk

from isal import igzip
have={f[:-7] for f in os.listdir(N+'/fna') if f.endswith('.fna.gz')}; sub=[j for j,a in enumerate(Xo.asm) if a in have]; print(len(have),len(sub),Xo.iloc[sub].order.nunique()); LUT=np.full(256,4,np.uint8)
for i,(a,b) in enumerate(zip(b'ACGT',b'acgt')): LUT[a]=i; LUT[b]=i
st_=np.concatenate([[0],np.cumsum([len(i) for i in g_ix])]); hs_=np.concatenate([[0],np.cumsum([len(i) for i in h_ix])]); t0=time.time(); OO=[];EE=[];OD=[]
for j in sub:
    if time.time()-t0>1500: break
    a=Xo.asm[j]; raw=igzip.open(f'{N}/fna/{a}.fna.gz').read(); s=None
    for q in raw.split(b'>')[1:]:
        k=q.find(b'\n'); 
        if len(q)-k>Xo.L[j]*.98 and (s is None): 
            x=LUT[np.frombuffer(q[k+1:].replace(b'\n',b''),np.uint8)]
            if len(x)==Xo.L[j]: s=x
    if s is None: continue
    I_=slice(st_[j],st_[j+1]); g=gix[I_]; co=gco[I_]; T_=np.zeros((2,4,4)); C5=np.zeros((2,25)); di=np.append(s[:-1].astype(np.int64)*5+s[1:],24); lab=np.full(len(s),-1,np.int8)
    for v in (False,True):
        for e_ in np.flatnonzero(co==v): lab[GT[g[e_],2]:GT[g[e_],3]]=int(v)
    for v in (0,1): C5[v]=np.bincount(di[lab==v],minlength=25); T_[v]=C5[v].reshape(5,5)[:4,:4]
    n=T_.sum((1,2)); at,gc9=AG.expect(T_,1,9,True); _,g8=AG.expect(T_,1,8,True); fs=AG.expect(T_,2,10)+AG.expect(T_,4,12); E=np.stack([at,g8,fs],1)*n[:,None]
    J=slice(hs_[j],hs_[j+1]); h=H[J]; hc=hco[J]; O=np.zeros((2,3))
    for c in range(3): 
        for v in (0,1): O[v,c]=((h[:,6]==c)&(h[:,7]==1)&(hc==v)).sum()
    OO.append(O);EE.append(E);OD.append(ocl[j])
OO=np.array(OO);EE=np.array(EE);OD=np.array(OD); print(len(OO),round(time.time()-t0)); f,_=pd.factorize(OD); nk2=f.max()+1; WW=np.random.default_rng(3).multinomial(nk2,np.ones(nk2)/nk2,size=1000); SC_=[]
for c,l in enumerate(('A/T tract','G/C tract','2 or 4 bp unit')):
    o=OO[:,:,c]; tt=o.sum(1); w=np.minimum(1,20/np.maximum(tt,1))[:,None]; bpv=None
    for nm_,e in (('per coding base',np.stack([cos[sub[:len(o)],0],cos[sub[:len(o)],1]],1) if len(o)==len(sub) else None),('composition',EE[:,:,c])):
        if e is None: continue
        e=e*(tt/np.maximum(e.sum(1),1e-9))[:,None]; A=np.zeros((nk2,2));B=np.zeros((nk2,2)); np.add.at(A,f,o*w); np.add.at(B,f,e*w); r=A.sum(0)/B.sum(0); R=(WW@A)/(WW@B); x=R[:,0]/R[:,1]; SC_.append((l,nm_,int(tt.sum()),r[0]/r[1],*np.percentile(x,[2.5,97.5]))); print(SC_[-1])
SC_=pd.DataFrame(SC_,columns='repeat control n lag_lead lo hi'.split()); pickle.dump((SC_,len(OO),nk2),open(N+'/path5.pkl','wb'))


# ---- Draw the new figure on pathways and the origin of replication

import matplotlib; matplotlib.use('Agg'); import natfig as nf, matplotlib.pyplot as plt, matplotlib as mpl; nf.style(); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.lines import Line2D
FD=STR_WORK+'/results/figures_nc'
def save(fig,nm): fig.savefig(f'figures_nc/{nm}.pdf'); fig.savefig(f'figures_nc/{nm}.png'); plt.close(fig)
OT,MAPS,per,rL,PC,CP2,CG2,EP,EG,LP,LG,ST,PA,WI=pickle.load(open(N+'/path4.pkl','rb')); SC_,nseq,_=pickle.load(open(N+'/path5.pkl','rb'))
gcx=EP[EP['repeat']=='G/C tract'].set_index('name').ratio; print('G/C enrichment against position of the pathway',stats.spearmanr(gcx.reindex(LP.name),LP.late_early)); 
code_path=r'''
fig=plt.figure(figsize=(nf.W,170*nf.MM)); od=EP[EP['repeat']=='G/C tract'].sort_values('ratio',ascending=False).name.tolist(); nr=len(od); y0,hh=.315,.60
h=fig.add_axes([.205,y0,.265,hh]); g=lambda c:EP.pivot(index='name',columns='repeat',values=c)[TY].loc[od].values; M_=np.log2(np.maximum(g('ratio'),.06)); sg_=(g('q')<.05); cm=LinearSegmentedColormap.from_list('d',['#A34A00','#E9A66B','#FFFFFF','#7FB2DA','#0B3C6F']); h.imshow(M_,cmap=cm,vmin=-2,vmax=2,aspect='auto'); fmt=lambda v:f'{v:.1f}' if v>=.95 else f'{v:.2f}'.lstrip('0')
for i in range(nr):
    for j in range(7): h.text(j,i,fmt(2**M_[i,j]) if M_[i,j]>-4 else '<.1',ha='center',va='center',fontsize=5,color='white' if abs(M_[i,j])>1.25 else (nf.INK if sg_[i,j] else '#7A7A7A'),fontweight='bold' if sg_[i,j] else 'normal')
h.set_xticks(range(7),['A/T\ntract','G/C\ntract','2 or 4\nbp','3\nbp','5, 7, 8\nbp','6 or 9\nbp','array']); h.xaxis.tick_top(); h.set_yticks(range(nr),od,fontsize=5.6); h.tick_params(length=0); [s.set_visible(False) for s in h.spines.values()]
b=fig.add_axes([.48,y0,.125,hh]); q=LP.set_index('name').loc[od]; yy_=np.arange(nr); nf.forest(b,q.late_early,q.lo,q.hi,yy_,nf.FIN,ms=2.6,lw=.7,fill=(q.q<.05).values); nf.logt(b,'x',[.5,1,2],['0.5','1','2']); b.set_xlim(.33,3.4); b.set_ylim(nr-.5,-.5); b.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks([]); b.spines['left'].set_visible(False); b.set_xlabel('Genes, late / early'); 
c=fig.add_axes([.765,.735,.225,.18]); L=[('A/T tracts','A/T tract'),('G/C tracts','G/C tract'),('2 or 4 bp units','2 or 4 bp unit'),('3 bp units','3 bp unit'),('5, 7, 8 bp units','5, 7 or 8 bp unit'),('6 or 9 bp units','6 or 9 bp unit'),('Arrays','array')]; s=ST.set_index('repeat').loc[[k for _,k in L]]; yc=np.arange(7)[::-1]; nf.forest(c,s.lag_lead,s.lo,s.hi,yc+.13,nf.FIN,ms=2.8,fill=((s.lo>1)|(s.hi<1)).values); s2=SC_[SC_.control=='composition'].set_index('repeat').loc[['A/T tract','G/C tract','2 or 4 bp unit']]; nf.forest(c,s2.lag_lead,s2.lo,s2.hi,yc[:3]-.2,nf.ACC,'D',ms=2.6,fill=((s2.lo>1)|(s2.hi<1)).values)
nf.logt(c,'x',[.8,1,1.2,1.4],['0.8','1','1.2','1.4']); c.set_xlim(.74,1.46); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.set_yticks(yc,[n for n,_ in L]); c.tick_params(axis='y',length=0); c.set_ylim(-.6,6.6); c.set_xlabel('Head-on / co-directional genes'); c.legend([Line2D([],[],marker='o',color=nf.FIN,ms=2.8,lw=.7),Line2D([],[],marker='D',color=nf.ACC,ms=2.6,lw=.7)],['per coding base','relative to composition'],loc='lower left',bbox_to_anchor=(-.35,1.0),ncols=2,columnspacing=.8,handletextpad=.3)
d=fig.add_axes([.765,.545,.225,.085]); xb=(np.arange(10)+.5)/10
for l_,c_,m_,ls_ in (('ribosomal genes','#8A8A8A','^',(0,(3,1.5))),('phage genes','#8A8A8A','v',(0,(3,1.5))),('G/C tracts',nf.GCc,'o','-'),('A/T tracts',nf.ATc,'D','-'),('arrays',nf.FIN,'s','-')): r_=CV[l_]; d.fill_between(xb,r_[1],r_[2],color=c_,alpha=.13,lw=0); d.plot(xb,r_[0],color=c_,lw=.8,ls=ls_); d.plot(xb,r_[0],m_,color=c_,ms=2.1,label=l_)
nf.logt(d,'y',[.5,1,2],['0.5','1','2']); d.set_ylim(.38,2.7); d.set_xlim(0,1); d.set_xticks([0,.5,1],['origin','half way','terminus']); d.set_ylabel('Relative to\nexpected'); d.legend(loc='lower left',bbox_to_anchor=(-.37,1.0),ncols=3,columnspacing=.7,handletextpad=.05,fontsize=5.6)
e=fig.add_axes([.765,y0,.225,.175]); q=PS.set_index(['what','how']); L4=[(n_,(k_,'vs composition')) for n_,k_ in L[:6]]+[('Arrays, all',('array, 5–9 bp unit','per Mb')),('Arrays, between genes',('array, 5–9 bp unit','intergenic, per intergenic Mb')),('Arrays, in genes',('array, 5–9 bp unit','in genes, per coding Mb'))]; r_=np.array([q.loc[k][['late_early','lo','hi']].values.astype(float) for _,k in L4]); ye=np.arange(9)[::-1]+1; nf.forest(e,r_[:,0],r_[:,1],r_[:,2],ye,nf.FIN,ms=2.8,fill=(r_[:,1]>1)|(r_[:,2]<1)); v=[x for x in VP if x[0]=='all'][0]; nf.forest(e,[v[1]],[v[2]],[v[3]],[0],nf.ACC,'D',ms=2.8,fill=[False]); nf.logt(e,'x',[.8,1,1.2],['0.8','1','1.2']); e.set_xlim(.78,1.24); e.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); e.set_yticks(range(10),['Share that varies']+[n for n,_ in L4][::-1]); e.tick_params(axis='y',length=0); e.set_ylim(-.6,9.6); e.set_xlabel('Repeats, late / early third')
f=fig.add_axes([.205,.055,.785,.185]); cc={0:nf.ATc,1:nf.GCc,2:'#E0A526',3:'#9AA7B3',4:nf.ISO,5:nf.FIN}; SH={'Burkholderia pseudomallei group':'B. pseudomallei','Xanthomonas oryzae':'X. oryzae','Xylella fastidiosa':'X. fastidiosa','Yersinia pestis':'Y. pestis','Neisseria meningitidis':'N. meningitidis','Neisseria gonorrhoeae':'N. gonorrhoeae','Helicobacter pylori':'H. pylori','Haemophilus influenzae':'H. influenzae','Campylobacter jejuni':'C. jejuni','Pseudomonas aeruginosa':'P. aeruginosa','Mycobacterium tuberculosis':'M. tuberculosis','Escherichia coli':'E. coli'}
for i,s_ in enumerate(CASES):
    x=MAPS[(MAPS.species==s_)&MAPS['var']]; X=np.where(x.right,x.d,-x.d); f.plot([-1,1],[11-i]*2,color=nf.LG,lw=.5,zorder=0)
    for k,c_ in cc.items(): u=x.c.values==k; f.vlines(X[u],11-i-.36,11-i+.36,color=c_,lw=.5)
f.axvline(0,color=nf.INK,lw=.6,ls=(0,(2,2)),zorder=0); f.set_xlim(-1.005,1.005); f.set_ylim(-.6,11.6); f.set_yticks(range(12),[r'$\it{'+SH[s_].replace(' ',r'\ ')+'}$'+f' ({int(OT.variable[OT.species==s_].iloc[0])})' for s_ in CASES][::-1]); f.tick_params(axis='y',length=0); f.set_xticks([-1,-.5,0,.5,1],['terminus','half way','origin','half way','terminus']); f.spines['left'].set_visible(False)
f.legend([Line2D([],[],marker='|',ls='',color=c_,ms=6,mew=1.3) for c_ in cc.values()],['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit'],loc='lower left',bbox_to_anchor=(0,.995),ncols=6,columnspacing=1.2,handletextpad=.1)
for l_,x_,y_ in (('a',.006,.965),('b',.485,.965),('c',.63,.965),('d',.63,.675),('e',.63,.497),('f',.006,.262)): fig.text(x_,y_,l_,fontsize=8,fontweight='bold',va='center')
'''
exec(code_path); save(fig,'Figure_6_pathways_origin')


# ---- Fix the margins, redraw Figure 5 without the replication panels, and draw the supplementary pathway figure

code_path=code_path.replace('.225,.18]','.21,.18]').replace('.225,.085]','.21,.085]').replace('.225,.175]','.21,.175]').replace('[.205,.055,.785,.185]','[.205,.055,.765,.185]')
exec(code_path)
# Shows: Figure_6: repeats by pathway and along the chromosome: heatmap of 43 pathways, late over early ratios, strand contrast and map of 12 species. A/T tracts are 1.30 times as frequent in head-on genes; most repeat types change by a tenth or less with position.
# Methods: Figure_6_pathways_origin.pdf, Figure_6_pathways_origin.png
# 1. Grouped Gene Ontology processes into 43 pathways; expected repeats follow coding length in each of 11,900 finished genomes.
# 2. Took origin and terminus of 2,244 chromosomes from GC skew and compared the last with the first 30% of the way between them.
# 3. Compared genes read against replication with genes read along with it, per coding base and relative to base composition in 197 genomes.
# 4. No genome counts for more than 20 repeats; bars are 95% intervals from resampling taxonomic orders.
# 5. Mapped the repeat loci that vary between strains on one chromosome for each of twelve species.
save(fig,'Figure_6_pathways_origin')
FC=pd.read_pickle(N+'/FC.pkl'); A1,A2,IGO=pickle.load(open(N+'/A12.pkl','rb')); xl=pd.ExcelFile('ncomms/Source_Data.xlsx'); F5a=xl.parse('Fig5a'); F5b=xl.parse('Fig5b')
code5=r'''
fig=plt.figure(figsize=(nf.W,118*nf.MM)); fmt=lambda v:f'{v:.1f}' if v>=.95 else f'{v:.2f}'.lstrip('0')
a=fig.add_axes([.145,.735,.195,.205]); ya=[2,1,0]
for y_,r,c_ in zip(ya,F5a.itertuples(),[nf.GCc,nf.ISO,nf.FIN]): nf.forest(a,[r.ratio],[r.lo],[r.hi],[y_],c_)
nf.logt(a,'x',[.1,.3,1,3]); a.set_xlim(.07,3.6); a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_yticks(ya,['G/C tracts ≥8 bp','4, 5, 7, 8 bp units','3, 6, 9 bp units']); a.tick_params(axis='y',length=0); a.set_ylim(-.6,2.6); a.set_xlabel('Rate in genes / between genes')
b=fig.add_axes([.145,.425,.195,.20])
for c_,k_,m_,l_ in ((nf.GCc,'gc_tracts','o','G/C tracts'),(nf.ISO,'units_4578','s','4, 5, 7, 8 bp units')): v=F5b[k_]/F5b[k_].mean(); b.plot(F5b.position_percent,v,'-',color=c_,lw=.9); b.plot(F5b.position_percent,v,m_,color=c_,ms=2.6,label=l_)
b.axhline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_xlabel('Position in gene (% of length)'); b.set_ylabel('Relative to average'); b.legend(loc='upper center'); b.set_xlim(0,100); b.set_ylim(.7,None)
h=fig.add_axes([.585,.10,.37,.71]); nmc={'Hypothetical or uncharacterized':'Hypothetical','Pili, adhesins, autotransporters':'Pili, adhesins','Sugar polymers: LPS, capsule':'LPS, capsule','Replication, repair, recombination':'Replication, repair','Other lipoproteins, membrane':'Other membrane'}
Pv=FC.pivot(index='cls',columns='repeat',values='ratio')[RC]; Lo=FC.pivot(index='cls',columns='repeat',values='lo')[RC]; Hi=FC.pivot(index='cls',columns='repeat',values='hi')[RC]; od=list(Pv['G/C tract'].sort_values(ascending=False).index); M_=np.log2(Pv.loc[od].values); sg_=((Lo.loc[od]>1)|(Hi.loc[od]<1)).values; cm=LinearSegmentedColormap.from_list('d',['#A34A00','#E9A66B','#FFFFFF','#7FB2DA','#0B3C6F']); im=h.imshow(M_,cmap=cm,vmin=-2,vmax=2,aspect='auto')
for i in range(M_.shape[0]):
    for j in range(6): h.text(j,i,fmt(2**M_[i,j]),ha='center',va='center',fontsize=5.4,color='white' if abs(M_[i,j])>1.25 else (nf.INK if sg_[i,j] else '#7A7A7A'),fontweight='bold' if sg_[i,j] else 'normal')
h.set_xticks(range(6),['A/T\ntract','G/C\ntract','2 or 4','3','5, 7, 8','6 or 9']); h.xaxis.tick_top(); h.set_yticks(range(len(od)),[nmc.get(c,c) for c in od]); h.tick_params(length=0); [s.set_visible(False) for s in h.spines.values()]; h.text(3.5,-2.35,'Unit length (bp)',ha='center',va='center',fontsize=6.5); h.plot([1.6,5.4],[-1.95,-1.95],color=nf.INK,lw=.5,clip_on=False)
cb=fig.add_axes([.968,.12,.008,.25]); cbar=fig.colorbar(im,cax=cb); cbar.set_ticks([-2,-1,0,1,2],labels=['¼','½','1','2','4']); cbar.outline.set_visible(False); cb.tick_params(length=1.5,labelsize=5.5); cb.set_title('obs. /\nexp.',fontsize=5.5,pad=3,loc='left',x=-1.5)
c=fig.add_axes([.145,.135,.195,.19])
for t_,l_,c_,m_ in (('convergent (3′ ends only)','gene ends only',nf.FIN,'o'),('same direction','one of each',nf.GREY,'^'),('divergent (promoters only)','promoters only',nf.MAG,'s')): q=IGO[IGO.gap==t_].set_index('repeat').loc[['array, 5-9 bp unit, 4+ copies','G/C tract','A/T tract','2 or 4 bp unit']]; nf.forest(c,q.ratio,q.lo,q.hi,np.arange(4)[::-1],c_,m_,label=l_)
nf.logt(c,'x',[.5,1,2],['0.5','1','2']); c.set_xlim(.43,2.3); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.set_yticks(range(4),['Arrays (5–9 bp)','G/C tracts','A/T tracts','2 or 4 bp units'][::-1]); c.tick_params(axis='y',length=0); c.set_ylim(-.6,3.6); c.set_xlabel('Between genes, observed / expected'); c.legend(loc='upper center',bbox_to_anchor=(.3,-.30),ncols=3,columnspacing=.7,handletextpad=.1)
for l_,x_,y_ in (('a',.006,.965),('b',.006,.65),('c',.415,.965),('d',.006,.345)): fig.text(x_,y_,l_,fontsize=8,fontweight='bold',va='center')
'''
exec(code5)
# Shows: Figure_5: where repeats sit in and between genes: rates, position in the gene, 22 gene classes and gene orientation. Arrays are 1.9 times as frequent as expected between gene ends and 0.51 times between promoters.
# Methods: Figure_5_repeats_in_genes.pdf, Figure_5_repeats_in_genes.png
# 1. Placed every repeat of 11,900 finished genomes in a gene or between genes; genes were classed by annotated name.
# 2. Expected counts follow coding length by class and intergenic length by orientation of the flanking genes.
# 3. No genome counts for more than 20 repeats; bars are 95% intervals from resampling taxonomic orders.
save(fig,'Figure_5_repeats_in_genes')
fig=plt.figure(figsize=(nf.W,84*nf.MM)); a=fig.add_axes([.07,.14,.33,.74]); cl_={'G/C tract':(nf.GCc,'o'),'frame-shifting':(nf.ISO,'s'),'6 or 9 bp unit':(nf.FIN,'^'),'array':(nf.MAG,'D')}
for l,(c_,m_) in cl_.items(): q=PA[(PA['repeat']==l)&(PA.exp>=10)&(PA.obs>0)]; a.plot(q.plain,q.adjusted,m_,ms=2.6,mfc='none',mec=c_,mew=.6,label={'G/C tract':'G/C tracts','frame-shifting':'all frame-shifting','6 or 9 bp unit':'6 or 9 bp units','array':'arrays'}[l])
a.plot([.1,6],[.1,6],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(a,'x',[.1,.3,1,3]); nf.logt(a,'y',[.1,.3,1,3]); a.set_xlim(.08,6); a.set_ylim(.08,6); a.legend(loc='upper left'); a.set_xlabel('Repeats in a pathway, observed / expected'); a.set_ylabel('Same, at equal chromosome position and strand')
b=fig.add_axes([.66,.14,.325,.74]); J=CP2[CP2.outcome=='number'].copy(); J=J.reindex(J.bc.abs().sort_values(ascending=False).index).head(16).sort_values('bc'); y=np.arange(len(J)); nf.forest(b,J.b,J.b-1.96*J.se,J.b+1.96*J.se,y+.16,nf.FIN,fill=J.replicated.values,ms=3); nf.forest(b,J.b_new,J.b_new-1.96*J.se_new,J.b_new+1.96*J.se_new,y-.16,nf.ISO,'s',fill=J.replicated.values,ms=2.8); b.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(y,J.name); b.tick_params(axis='y',length=0); b.set_xlabel('Log$_2$ change in number of arrays per SD of pathway content'); b.legend([Line2D([],[],marker='o',color=nf.FIN,ms=3,lw=.8),Line2D([],[],marker='s',color=nf.ISO,ms=2.8,lw=.8)],['finished genomes','new species'],loc='lower left',bbox_to_anchor=(-.2,1.0),ncols=2)
fig.text(.006,.965,'a',fontsize=8,fontweight='bold',va='center'); fig.text(.43,.965,'b',fontsize=8,fontweight='bold',va='center')
# Shows: Supplementary_Figure_9: pathway enrichment before and after holding chromosome position and strand fixed, and pathway content against number of arrays in two sets of species.
# Methods: Supplementary_Figure_9_pathways.pdf, Supplementary_Figure_9_pathways.png
# 1. Compared repeats per pathway with coding length, first over the whole chromosome and then within each tenth of the way from origin to terminus and each strand.
# 2. Pathway content is the number of annotated families of a pathway in a genome, tested by phylogenetic regression with genome size, GC content and total families.
# 3. Shows the 16 pathways with the largest combined effects; filled marks replicate at 5% false discovery rate without inflation correction.
save(fig,'Supplementary_Figure_9_pathways')


# ---- Print the exact values quoted in the new text and fix one axis label

f_=lambda r:f"{r.ratio:.2f} ({r.lo:.2f}-{r.hi:.2f}) obs {r.obs} q {r.q:.1e}"
for l,ns in {'G/C tract':['DNA restriction and modification','Pilus assembly','Type II secretion','Cell adhesion','Sporulation and germination','Lipopolysaccharide and O antigen','Translation','Nucleotide synthesis','TCA cycle'],'6 or 9 bp unit':['Cell adhesion','Chromosome segregation','Protein folding and stress','DNA restriction and modification'],'array':['Sec and Tat export','Chromosome segregation','TCA cycle','Nucleotide synthesis','Amino acid synthesis','Glycolysis and gluconeogenesis'],'5, 7 or 8 bp unit':['Lipopolysaccharide and O antigen','Sporulation and germination']}.items():
    for n in ns: print(l,'|',n,'|',f_(EP[(EP['repeat']==l)&(EP.name==n)].iloc[0]))
print(((LP.q<.05)&(LP.late_early<1)).sum(),((LP.q<.05)&(LP.late_early>1)).sum(),len(LP)); print({l:(int(((g.q<.05)&(g.ratio>1)).sum()),int(((g.q<.05)&(g.ratio<1)).sum()),int(g.q.notna().sum())) for l,g in EG.groupby('repeat')}); print(LP[LP.name.isin(['Translation','Respiration and ATP synthesis','Lipopolysaccharide and O antigen','Chromosome segregation','Virus-related','Flagellum assembly and motility'])].round(2).to_string()); print(PA.groupby('repeat').size(),len(P2P),fc[list(P2P)].sum()/fc.sum())
q=EG[EG['repeat'].isin(['array'])&(EG.q<.05)&(EG.ratio>1)]; print(q[['name','obs','exp','ratio','genomes']].round(1).to_string())
# which gene family carries the export arrays
s=H1[(H1[:,4]>=5)&(H1[:,5]>=4)]; i=pd.Series(s[:,8]).value_counts(); ex=[p for p in i.index if p>=0 and PN.index('Sec and Tat export') in P2P.get(p,[])][:4]; print([(plist[p],int(i[p])) for p in ex])
fig=plt.figure(figsize=(nf.W,84*nf.MM)); a=fig.add_axes([.07,.14,.33,.74])
for l,(c_,m_) in cl_.items(): q=PA[(PA['repeat']==l)&(PA.exp>=10)&(PA.obs>0)]; a.plot(q.plain,q.adjusted,m_,ms=2.6,mfc='none',mec=c_,mew=.6,label={'G/C tract':'G/C tracts','frame-shifting':'all frame-shifting','6 or 9 bp unit':'6 or 9 bp units','array':'arrays'}[l])
a.plot([.1,6],[.1,6],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(a,'x',[.1,.3,1,3]); nf.logt(a,'y',[.1,.3,1,3]); a.set_xlim(.08,6); a.set_ylim(.08,6); a.legend(loc='upper left'); a.set_xlabel('Repeats in a pathway, observed / expected'); a.set_ylabel('Same, at equal chromosome position and strand')
b=fig.add_axes([.66,.14,.325,.74]); y=np.arange(len(J)); nf.forest(b,J.b,J.b-1.96*J.se,J.b+1.96*J.se,y+.16,nf.FIN,fill=J.replicated.values,ms=3); nf.forest(b,J.b_new,J.b_new-1.96*J.se_new,J.b_new+1.96*J.se_new,y-.16,nf.ISO,'s',fill=J.replicated.values,ms=2.8); b.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(y,J.name); b.tick_params(axis='y',length=0); b.set_xlabel('Log$_2$ arrays per SD of pathway content'); b.legend([Line2D([],[],marker='o',color=nf.FIN,ms=3,lw=.8),Line2D([],[],marker='s',color=nf.ISO,ms=2.8,lw=.8)],['finished genomes','new species'],loc='lower left',bbox_to_anchor=(-.2,1.0),ncols=2)
fig.text(.006,.965,'a',fontsize=8,fontweight='bold',va='center'); fig.text(.43,.965,'b',fontsize=8,fontweight='bold',va='center')
# Shows: Supplementary_Figure_9: pathway enrichment before and after holding chromosome position and strand fixed, and pathway content against number of arrays in two sets of species.
# Changed: shorter axis label in panel b
# Methods: Supplementary_Figure_9_pathways.pdf, Supplementary_Figure_9_pathways.png
# 1. Compared repeats per pathway with coding length, first over the whole chromosome and then within each tenth of the way from origin to terminus and each strand.
# 2. Pathway content is the number of annotated families of a pathway in a genome, tested by phylogenetic regression with genome size, GC content and total families.
# 3. Shows the 16 pathways with the largest combined effects; filled marks replicate at 5% false discovery rate without inflation correction.
save(fig,'Supplementary_Figure_9_pathways')

