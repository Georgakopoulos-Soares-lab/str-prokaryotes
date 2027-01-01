# Repeats in 22 gene classes and between genes (Supplementary Figs. 22 to 24)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.

# ---- Place every repeat in the finished-genome panel relative to genes, with gene names and classes

open(N+'/src/genecls.py','w').write(r'''# functional classes from annotation names; the first matching rule wins
import re
RULES=[('Hypothetical or uncharacterized',r'hypothetical protein|uncharacteri[sz]ed|^DUF\d+|DUF\d+ (domain|family)|unknown function|^UPF\d+|UPF\d+ family'),
('Toxin-antitoxin',r'antitoxin|toxin-antitoxin|\btoxin\b.*(family|system)|addiction module|four helix bundle protein$^|type II toxin'),
('Restriction-modification',r'restriction|(DNA|type I+|N-6|N6|adenine|cytosine|site-specific).*(methyltransferase|methylase)|modification methylase|specificity (subunit|protein)|HsdM|HsdR'),
('Phage defense, CRISPR',r'CRISPR|Cas\d|abortive infection|\bAbi|retron|defen[sc]e system|BREX|Cascade|anti-phage'),
('Transposase, integrase',r'transposase|integrase|IS\d+ family|insertion element|recombinase family|reverse transcriptase|resolvase|conjugat|mobiliz|relaxase|plasmid'),
('Phage',r'phage|capsid|terminase|portal protein|holin|tail (fiber|protein|tape|sheath|assembly)|baseplate|virion'),
('Pili, adhesins, autotransporters',r'autotransporter|adhesin|adhesion|h[a]?emagglutinin|fimbri|pilin|pilus|pili\b|type IV pil|S-layer|intimin|invasin|YadA|curli|surface protein|surface-anchor|LPXTG|cell wall anchor|Ig-like|fibronectin type III|collagen|cadherin|opacity|Opa\b|PE family|PPE family|PE-PGRS|cell surface'),
('Outer membrane, iron uptake',r'TonB|outer membrane|porin|siderophore|h[a]?emoglobin|heme|BamA|transferrin|lactoferrin'),
('Sugar polymers: LPS, capsule',r'glycosyl ?transferase|lipopolysaccharide|O-antigen|capsul|polysaccharide|lipooligosaccharide|lipid A|heptosyltransferase|exopolysaccharide|polymerase Wzy|flippase|sialyl|teichoic|cellulose synth'),
('Flagella, chemotaxis',r'flagell|chemotaxis|motility'),
('Secretion systems',r'secretion|T\dSS|\bTat|Sec[A-Y]\b|VgrG|Hcp|Rhs|type VI|type III|effector'),
('Regulators, signaling',r'transcription(al)? (regulator|repressor|activator|factor)|regulator|repressor|sigma|histidine kinase|sensor|GGDEF|EAL domain|cyclic|helix-turn-helix|HTH|DNA-binding protein|two-component|serine/threonine.*kinase'),
('Replication, repair, recombination',r'DNA (polymerase|gyrase|topoisomerase|helicase|ligase|repair|primase|mismatch|replication|recombination|glycosylase|translocase)|helicase|topoisomerase|MutS|MutL|exonuclease|excinuclease|Rec[A-Z]\b|Uvr|Holliday|replicat|partition|nucleoid|chromosome segregation|endonuclease|RadA'),
('Translation',r'ribosom|tRNA|elongation factor|initiation factor|aminoacyl|release factor|rRNA|translation|peptide chain'),
('RNA synthesis and decay',r'RNA polymerase|ribonuclease|RNase|transcription|RNA-binding|cold[- ]shock|RNA helicase'),
('Cell wall, division',r'peptidoglycan|penicillin-binding|murein|cell division|Fts[A-Z]|UDP-N-acetylmur|alanyl-D-alanine|D-alanine|septum|rod shape|lytic|transpeptidase|LysM|SH3 domain|N-acetylmuramoyl|cell wall'),
('Proteases, chaperones',r'protease|peptidase|chaperon|GroE|DnaK|DnaJ|Clp|Lon\b|proteasome|heat shock|disulfide|peptidyl-prolyl|trigger factor'),
('Polyketide, peptide synthases',r'polyketide|non-ribosomal|nonribosomal|amino acid adenylation|acyl carrier|condensation domain|beta-ketoacyl synthase N'),
('Transporters',r'transporter|permease|ABC|MFS|efflux|symport|antiport|channel|uptake|exporter|importer|substrate-binding|P-type ATPase|PTS '),
('Other lipoproteins, membrane',r'lipoprotein|membrane'),
('Metabolic enzymes',r'ase\b|ase[ ,/]|enzyme|cytochrome|ferredoxin|oxidase|NADH|ATP synthase|thioredoxin|biosynth|cofactor')]
RX=[(n,re.compile(r,re.I if n not in('Pili, adhesins, autotransporters',) else re.I)) for n,r in RULES]
def cls(p):
    if not p: return 'Hypothetical or uncharacterized'
    for n,r in RX:
        if r.search(p): return n
    return 'Other named'
''')
import importlib, genecls, genes2; importlib.reload(genecls)
t0=time.time(); LOC=genes2.panel_loci(N,Rp[['vol','i','asm','acc']]); print(len(LOC),round(time.time()-t0))
kind=dict(zip(Rp.acc,Rp.akind))
# repeat classes
def rclass(st,ln,k,u):
    c=np.full(len(st),-1,np.int8); gc1=(k==1)&((u==1)|(u==2))
    c[(k==1)&~gc1&(ln>=9)]=0; c[gc1&(ln>=8)]=1; c[((k==2)&(ln>=10))|((k==4)&(ln>=12))]=2; c[(k==3)&(ln>=12)]=3; c[np.isin(k,(5,7,8))]=4; c[np.isin(k,(6,9))]=5
    return c
RC=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit']
pid={}; plist=[]; GT=[]; HT=[]; GN=[]; IG=[]; dna={}
from concurrent.futures import ThreadPoolExecutor
panel=list(Q.index)
for gi,a in enumerate(panel):
    f=f'{N}/gp/{a}.pk'
    if not os.path.exists(f): continue
    reg,cds,rna=pickle.load(open(f,'rb')); by=collections.defaultdict(list)
    for c in cds: by[c[0]].append(c)
    for ri,r in enumerate(reg):
        L=by.get(r[0]); loc=LOC.get(r[0])
        if not L or loc is None: continue
        chrom=r[3]=='chromosome'
        s=np.array([c[1]-1 for c in L]);e=np.array([c[2] for c in L]);o=np.argsort(s,kind='stable'); s=s[o];e=e[o]; strand=np.array([L[x][3]=='+' for x in o])
        pi=np.empty(len(o),np.int32)
        for j,x in enumerate(o):
            p=L[x][4]
            if p is None: pi[j]=-1; continue
            q=pid.get(p)
            if q is None: q=pid[p]=len(plist); plist.append(p)
            pi[j]=q
            if (L[x][5]=='dnaA' or p=='chromosomal replication initiator protein DnaA') and chrom: dna.setdefault((a,r[0]),int(s[j]))
        ps=np.array([L[x][7] for x in o])
        GT.append(np.column_stack([np.full(len(o),gi),np.full(len(o),ri),s,e,strand,pi,ps]).astype(np.int32))
        st,ln,k,u=loc; c=rclass(st,ln,k,u); m=c>=0; st,ln,k,u,c=st[m],ln[m],k[m],u[m],c[m]
        cm=np.maximum.accumulate(e); j=np.searchsorted(s,st,'right')-1; en=st+ln; hit=np.full(len(st),-1)
        for d in (0,1):
            jj=j-d; q=np.where(jj>=0,jj,0); okk=(jj>=0)&(hit<0)&(e[q]>=en); hit[okk]=q[okk]
        part=(hit<0)&(((j>=0)&(e[np.maximum(j,0)]>st))|((j+1<len(s))&(s[np.minimum(j+1,len(s)-1)]<en)))
        up=np.where(j>=0,j,-1); dnn=np.where(j+1<len(s),j+1,-1)
        dl=np.where(up>=0,st-e[np.maximum(up,0)],10**8); dr=np.where(dnn>=0,s[np.maximum(dnn,0)]-en,10**8)
        g=lambda ix,arr,na: np.where(ix>=0,arr[np.maximum(ix,0)],na)
        HT.append(np.column_stack([np.full(len(st),gi),np.full(len(st),ri),st,ln,k,ln//k,c,np.where(hit>=0,1,np.where(part,2,0)),g(hit,pi,-1),g(hit,s,-1),g(hit,e,-1),g(hit,strand,-1),g(up,pi,-1),g(up,strand,-1),dl,g(dnn,pi,-1),g(dnn,strand,-1),dr,(u.astype(np.int64)&3) if len(u) else np.zeros(0)]).astype(np.int32))
        # intergenic gaps by orientation of the neighbours
        gs=cm[:-1]; ge=s[1:]; w=ge-gs; mm=w>0; t=np.where(strand[:-1]==strand[1:],0,np.where(strand[:-1],1,2)) # 0 same direction, 1 convergent, 2 divergent
        IG.append([gi,ri,chrom]+[int(np.minimum(w[mm&(t==q)],10**6).sum()) for q in (0,1,2)]+[int(w[mm&(t==q)&(w<=2000)].sum()) for q in(0,1,2)])
    GN.append(gi)
GT=np.concatenate(GT); HT=np.concatenate(HT); HC='gi ri st ln k cp c where fam gs ge gstr ufam ustr udist dfam dstr ddist base'.split(); IG=np.array(IG)
np.savez(N+'/panelgenes.npz',GT=GT,HT=HT,IG=IG,pl=np.array(plist),panel=np.array(panel)); pickle.dump(dna,open(N+'/dnaA.pkl','wb')); print(GT.shape,HT.shape,len(plist),len(dna),round(time.time()-t0))
print(len(os.listdir(N+'/case')),len(os.listdir(N+'/win')))


# ---- Repeat rates by functional class of gene, with intervals over taxonomic orders

print(GT.shape,HT.shape,len(plist),len(dna),len(os.listdir(N+'/case')),len(os.listdir(N+'/win')))
import genecls; importlib.reload(genecls)
CLN=[n for n,_ in genecls.RULES]; CLN=CLN+['Other named']; ci={n:i for i,n in enumerate(CLN)}
pc=np.array([ci[genecls.cls(p)] for p in plist]+[ci['Hypothetical or uncharacterized']])
ordr=pd.factorize(Q.order.astype(str).values)[0]; nG=len(panel); nC=len(CLN)
bp=np.zeros((nG,nC)); np.add.at(bp,(GT[:,0],pc[GT[:,5]]),GT[:,3]-GT[:,2])
D=pd.DataFrame(HT,columns=HC); ing=D[D['where']==1]
top=pd.Series(np.bincount(pc[GT[:,5]],minlength=nC),CLN); print(top.to_string())
ot=collections.Counter(); 
fcnt=np.bincount(GT[:,5][GT[:,5]>=0],minlength=len(plist)); 
for c in ('Other named','Other lipoproteins, membrane'): 
    ii=np.flatnonzero(pc[:-1]==ci[c]); ii=ii[np.argsort(-fcnt[ii])][:25]; print(c,[(plist[i],int(fcnt[i])) for i in ii])
def mh(o,e_bp,n_tot,bp_tot,g=None): # O and E summed over genomes: E = genome rate x class bp
    return o.sum(0)/ (e_bp).sum(0)
rng=np.random.default_rng(3); no=ordr.max()+1; W=rng.multinomial(no,np.ones(no)/no,size=1000)
rows=[]
for r in range(6):
    o=np.zeros((nG,nC)); q=ing[ing.c==r]; np.add.at(o,(q.gi.values,pc[q.fam.values]),1); tot=o.sum(1); E=tot[:,None]*bp/np.maximum(bp.sum(1),1)[:,None]
    Oo=np.zeros((no,nC));Eo=np.zeros((no,nC)); 
    # each genome gets at most the weight of 20 repeats so that no single species dominates
    w=np.minimum(1,20/np.maximum(tot,1)); np.add.at(Oo,ordr,o*w[:,None]); np.add.at(Eo,ordr,E*w[:,None]); B=(W@Oo)/np.maximum(W@Eo,1e-9); lo,hi=np.percentile(B,[2.5,97.5],axis=0)
    for c in range(nC): rows.append((RC[r],CLN[c],int(o[:,c].sum()),E[:,c].sum(),Oo[:,c].sum()/Eo[:,c].sum(),lo[c],hi[c],int((o[:,c]>0).sum())))
FC=pd.DataFrame(rows,columns='repeat cls obs exp ratio lo hi genomes'.split())
print(FC.pivot(index='cls',columns='repeat',values='ratio')[RC].round(2).to_string()); print(FC[FC.repeat=='G/C tract'].round(2).to_string()); print(FC[FC.repeat=='5, 7 or 8 bp unit'].round(2).to_string())


# ---- Arrays inside genes by class, and where intergenic repeats sit relative to gene starts and ends

def classratio(q,cap=20):
    o=np.zeros((nG,nC)); np.add.at(o,(q.gi.values,pc[q.fam.values]),1); tot=o.sum(1); E=tot[:,None]*bp/np.maximum(bp.sum(1),1)[:,None]; w=np.minimum(1,cap/np.maximum(tot,1))[:,None]
    Oo=np.zeros((no,nC));Eo=np.zeros((no,nC)); np.add.at(Oo,ordr,o*w); np.add.at(Eo,ordr,E*w); B=(W@Oo)/np.maximum(W@Eo,1e-9); lo,hi=np.nanpercentile(B,[2.5,97.5],axis=0)
    return pd.DataFrame(dict(cls=CLN,obs=o.sum(0).astype(int),exp=E.sum(0),ratio=Oo.sum(0)/Eo.sum(0),lo=lo,hi=hi,genomes=(o>0).sum(0)))
A1=classratio(ing[(ing.c==4)&(ing.cp>=4)]); A2=classratio(ing[(ing.c==5)&(ing.cp>=4)]); print(A1.round(2).to_string()); print(A2[['cls','obs','ratio','lo','hi']].round(2).to_string())
# intergenic: observed vs intergenic length by orientation of the two neighbours
D0=D[(D['where']==0)&(D.ustr>=0)&(D.dstr>=0)].copy(); D0['gap']=D0.udist+D0.ddist+D0.ln; D0['ori']=np.where(D0.ustr==D0.dstr,0,np.where(D0.ustr==1,1,2)); D0=D0[D0.gap<=2000]
ig=pd.DataFrame(IG,columns='gi ri chrom t0 t1 t2 s0 s1 s2'.split()).groupby('gi')[['s0','s1','s2']].sum().reindex(range(nG)).fillna(0).values
rr=[]
for nm,q in [(RC[r],D0[D0.c==r]) for r in range(6)]+[('array, 5-9 bp unit, 4+ copies',D0[(D0.k>=5)&(D0.cp>=4)])]:
    o=np.zeros((nG,3)); np.add.at(o,(q.gi.values,q.ori.values),1); tot=o.sum(1); E=tot[:,None]*ig/np.maximum(ig.sum(1),1)[:,None]; w=np.minimum(1,20/np.maximum(tot,1))[:,None]
    Oo=np.zeros((no,3));Eo=np.zeros((no,3)); np.add.at(Oo,ordr,o*w); np.add.at(Eo,ordr,E*w); B=(W@Oo)/(W@Eo); lo,hi=np.percentile(B,[2.5,97.5],axis=0); 
    for t_,l in enumerate(('same direction','convergent (3′ ends only)','divergent (promoters only)')): rr.append((nm,l,int(o[:,t_].sum()),Oo[:,t_].sum()/Eo[:,t_].sum(),lo[t_],hi[t_]))
IGO=pd.DataFrame(rr,columns='repeat gap obs ratio lo hi'.split()); print(IGO.round(2).to_string()); print(len(os.listdir(N+'/case')),len(os.listdir(N+'/win')))
FC.to_pickle(N+'/FC.pkl'); pickle.dump((A1,A2,IGO),open(N+'/A12.pkl','wb'))

