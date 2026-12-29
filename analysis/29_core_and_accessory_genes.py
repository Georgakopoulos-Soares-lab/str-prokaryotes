"""Repeats in core and accessory genes of twelve species and in conserved and accessory families of 227 genera (Fig. 7, Supplementary Fig. 18, Supplementary Data 10); needs src/accessory.py and accessory2.py

Original analysis cells in the order they were run. Run 00_setup.py first, in the same Python session.
"""

# ---- Start placing repeats in core and accessory genes of twelve species
# protein clusters per strain with pseudogenes placed by their neighbors, and repeats in core and accessory genes
import isal
from isal import igzip
code=r'''
import sys,os,pickle,collections,numpy as np,pandas as pd,subprocess,glob
N=sys.argv[1]; case=sys.argv[2]; sys.path.insert(0,N+'/src'); import caselib as CL
k_=case.replace(' ','_'); d=pickle.load(open(f'{N}/case/out_{k_}.pk','rb')); a=pickle.load(open(f'{N}/case/an_{k_}.pk','rb')); T=a['T']; R=d['R'].copy(); n=len(d['asms']); cl=R[:,5].copy(); 
# order genes along each contig, then give a pseudogene the cluster that most often lies between the same two neighbors
o=np.lexsort((R[:,2],R[:,1],R[:,0])); c=cl[o]; same=lambda i,j:(R[o[i],0]==R[o[j],0])&(R[o[i],1]==R[o[j],1]); m=len(o); between=collections.defaultdict(collections.Counter)
i=np.arange(1,m-1); ok=same(i-1,i)&same(i,i+1)&(c[i-1]>=0)&(c[i+1]>=0)&(c[i]>=0)
for x,y,z in zip(c[i[ok]-1],c[i[ok]],c[i[ok]+1]): between[(min(x,z),max(x,z))][y]+=1
i2=i[same(i-1,i)&same(i,i+1)&(c[i-1]>=0)&(c[i+1]>=0)&(c[i]<0)]; res=0
for j in i2:
    q=between.get((min(c[j-1],c[j+1]),max(c[j-1],c[j+1])))
    if q:
        y,ct=q.most_common(1)[0]
        if ct>=2 or n<30: cl[o[j]]=y; res+=1
P0=np.zeros((n,d['nclu']),bool); q=R[:,5]>=0; P0[R[q,0],R[q,5]]=True; P=np.zeros((n,d['nclu']),bool); q=cl>=0; P[R[q,0],cl[q]]=True; f0=P0.mean(0); f=P.mean(0)
T=T.reset_index(drop=True); T['cl2']=np.where(T.g>=0,cl[np.maximum(T.g.values,0)],-1); st=dict(case=case,n=n,clusters=int(d['nclu']),pseudo=int((R[:,5]<0).sum()),placed=res,genes=len(R)); print(st,flush=True)
out=dict(st=st,f=f,f0=f0,cl=cl,R=R,T=T[['gi','acc','st','ln','k','cp','unit','c','g','cl2','key']],L=a['L'],asms=d['asms'],cname=[d['cname'].get(k,'') for k in range(d['nclu'])],regs=[[r[:4] for r in x] for x in d['regs']],cls=a['cl'])
pickle.dump(out,open(f'{N}/scr/acc_{k_}.pkl','wb'),protocol=4)
'''
open(N+'/src/accessory.py','w').write(code)
CASES=sorted(CSx.case.unique()); lg=open(N+'/scr/acc.log','w')
PRC=subprocess.Popen(['bash','-c',' ; '.join(f'"{sys.executable}" {N}/src/accessory.py {N} "{c}"' for c in CASES)],stdout=lg,stderr=subprocess.STDOUT,start_new_session=True); time.sleep(15); print(open(N+'/scr/acc.log').read())

# ---- Compare repeat rates in core and accessory genes
while PRC.poll() is None: time.sleep(2)
print(open(N+'/scr/acc.log').read()[-900:])
RCn=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit','Array']
def rcl(T):
    k,ln,c=T.k.values,T.ln.values,T.c.values; ok=((c==0)&(ln>=9))|((c==1)&(ln>=8))|((k==2)&(ln>=10))|((k==4)&(ln>=12))|((k==3)&(ln>=12))|((k>=5)&(T.cp.values>=3)); return np.where(ok,c,-1)
BND=[-.01,.15,.95,1.01]; LABS=['Rare','Intermediate','Core']
def binf(f): return np.digitize(f,[.15,.95])
rows=[];ST=[]; ACC={}
for c in CASES:
    d=pickle.load(open(f"{N}/scr/acc_{c.replace(' ','_')}.pkl",'rb')); ACC[c]=d; ST.append(d['st']); R_,cl,T=d['R'],d['cl'],d['T']; n=d['st']['n']
    for nm,f in (('placed',d['f']),('intact only',d['f0'])):
        b=binf(f); m=cl>=0 if nm=='placed' else R_[:,5]>=0; use=cl if nm=='placed' else R_[:,5]; bp=np.bincount(b[use[m]],weights=(R_[m,3]-R_[m,2]),minlength=3); ng=np.bincount(b[use[m]],minlength=3)
        gcl=np.where(T.g>=0,use[np.maximum(T.g.values,0)],-1); q=rcl(T); 
        for r in range(7):
            mm=(gcl>=0)&((q==r) if r<6 else ((T.k.values>=5)&(T.cp.values>=4))); o=np.bincount(b[gcl[mm]],minlength=3)
            for j in range(3): rows.append((c,nm,RCn[r],LABS[j],o[j],bp[j],ng[j],n))
AR=pd.DataFrame(rows,columns='case how rep cls obs bp genes n'.split())
A=AR[(AR.how=='placed')&(AR.rep=='Array')]; print((A.pivot(index='case',columns='cls',values='bp').pipe(lambda x:x.div(x.sum(1),axis=0))).round(3).to_string())
def ratio(D,a='acc'):
    out=[]
    for (h,r),g in D.groupby(['how','rep']):
        for c,x in g.groupby('case'): x=x.set_index('cls'); o1,b1=x.obs[['Rare','Intermediate']].sum(),x.bp[['Rare','Intermediate']].sum(); o0,b0=x.obs.Core,x.bp.Core; out.append((h,r,c,o1/n,o0/n,(o1/b1)/(o0/b0) if o0 else np.nan))
    return pd.DataFrame(out,columns='how rep case acc core ratio'.split())
RR=ratio(AR); print(RR.pivot_table(index='case',columns=['how','rep'],values='ratio')['placed'][RCn].round(2).to_string()); print(RR.pivot_table(index='case',columns=['how','rep'],values='ratio')['intact only'][RCn].round(2).to_string()); print(sh('free -g|head -2'))

# ---- Start the sensitivity checks for core and accessory genes
code=r'''
# core and accessory genes: looser protein clusters, and expected repeat numbers from the dinucleotide content of each gene group
import sys,os,pickle,collections,subprocess,shutil,glob,numpy as np,pandas as pd
N,case,mm=sys.argv[1:4]; sys.path.insert(0,N+'/src'); import cases,agglib as AG
from isal import igzip
k_=case.replace(' ','_'); d=pickle.load(open(f'{N}/scr/acc_{k_}.pkl','rb')); R=d['R']; cl=d['cl']; asms=d['asms']; n=len(asms); CD=N+'/case'; nclu=len(d['f'])
best={}; off=np.searchsorted(R[:,0],np.arange(n+1))
for gi,a in enumerate(asms):
    reg,cds=cases.gff(f'{CD}/{a}.gff.gz'); sq=dict(cases.faa(f'{CD}/{a}.faa.gz')); assert len(cds)==off[gi+1]-off[gi]
    for c,k in zip(cds,R[off[gi]:off[gi+1],5]):
        if k>=0:
            s=sq.get(c[4])
            if s and (k not in best or len(s)>len(best[k])): best[k]=s
tmp=f'{N}/fcase/t_{k_}'; os.makedirs(tmp,exist_ok=True)
open(tmp+'/p.fa','w').write(''.join(f'>{k}\n{s}\n' for k,s in best.items()))
subprocess.run([mm,'easy-cluster',tmp+'/p.fa',tmp+'/c',tmp+'/t','--min-seq-id','0.5','-c','0.5','--cov-mode','0','--threads','1','-v','1'],check=True)
m50=np.arange(nclu); ids={}
for l in open(tmp+'/c_cluster.tsv'): r,m=l.split(); m50[int(m)]=ids.setdefault(r,len(ids))
shutil.rmtree(tmp); P=np.zeros((n,len(ids)),bool); q=cl>=0; P[R[q,0],m50[cl[q]]]=True; f50=P.mean(0)[m50]
CMP=bytes.maketrans(b'ACGTacgt',b'0123'*2); enc=np.full(256,4,np.uint8); enc[list(b'ACGT')]=[0,1,2,3]; enc[list(b'acgt')]=[0,1,2,3]
spec=[(1,8),(1,9),(2,10),(4,12),(3,12)]+[(k,3*k) for k in range(5,10)]+[(k,4*k) for k in range(5,10)]; out=[]
for fn in sorted(glob.glob(N+'/fcase/*.fna.gz')):
    a=os.path.basename(fn)[:-7]
    if a not in asms: continue
    gi=asms.index(a); txt=igzip.open(fn,'rb').read(); S={}
    for x in txt.split(b'>')[1:]: h,s=x.split(b'\n',1); S[h.split()[0].decode()]=enc[np.frombuffer(s.replace(b'\n',b''),np.uint8)]
    x=R[off[gi]:off[gi+1]]; c=cl[off[gi]:off[gi+1]]; reg=[r[0] for r in d['regs'][gi]]
    for nm,f in (('80',d['f']),('50',f50)):
        for lab,sel in (('Core',(c>=0)&(f[np.maximum(c,0)]>=.95)),('Accessory',(c>=0)&(f[np.maximum(c,0)]<.95))):
            T=np.zeros((4,4),np.int64); bp=0
            for r,s,e in x[sel][:,1:4]:
                if r<0: continue
                g=S[reg[r]][s:e]; g=g[g<4]; bp+=len(g); np.add.at(T,(g[:-1],g[1:]),1)
            ex={}
            for k,L in spec:
                if k==1: at,gc=AG.expect(T,1,L,True); ex[(k,L)]=(float(at[0])*bp,float(gc[0])*bp)
                else: ex[(k,L)]=float(AG.expect(T,k,L)[0])*bp
            out.append((case,a,nm,lab,bp,int(sel.sum()),float((T.sum(1)[1]+T.sum(1)[2])/T.sum()),ex))
d['m50']=m50; d['f50']=f50; d['exp']=pd.DataFrame(out,columns='case asm clus cls bp genes gc ex'.split()); d['st']['clusters50']=len(ids); pickle.dump(d,open(f'{N}/scr/acc_{k_}.pkl','wb'),4); print(case,len(ids),len(out),flush=True)
'''
open(N+'/src/accessory2.py','w').write(code); mm=sh('command -v mmseqs').split()[0]; print(sh(mm+' version'))
cmd=lambda cs:' ; '.join(f'"{sys.executable}" {N}/src/accessory2.py {N} "{c}" {mm}' for c in cs)
lg2=[open(f'{N}/scr/acc2_{i}.log','w') for i in (0,1)]; order_=sorted(CASES,key=lambda c:-ACC[c]['st']['clusters']); ACC.clear(); gc.collect()
P2=[subprocess.Popen(['bash','-c',cmd(order_[i::2])],stdout=lg2[i],stderr=subprocess.STDOUT,start_new_session=True) for i in (0,1)]; time.sleep(16); print([open(f'{N}/scr/acc2_{i}.log').read() for i in (0,1)])

# ---- Compare repeats in conserved and accessory families across genera
gen=(Q.phylum.astype(str)+'|'+Q.genus.astype(str)).values; vc=pd.Series(gen).value_counts(); big=vc[(vc>=10)&~vc.index.str.endswith(('|nan','|None','|'))]; print(len(big),big.sum(),big.head(5).to_dict())
hyp=np.array([genecls.cls(p)=='Hypothetical or uncharacterized' for p in plist]+[True]); H=pd.DataFrame(HT,columns=HC); H=H[H['where']==1]
so=np.argsort(GT[:,0],kind='stable'); assert (np.diff(GT[:,0])>=0).all(); offg=np.searchsorted(GT[:,0],np.arange(len(Q)+1)); hs=H.sort_values('gi',kind='stable'); offh=np.searchsorted(hs.gi.values,np.arange(len(Q)+1)); hv=hs[['fam','c','k','cp']].values
LAB2=['Rare','Intermediate','Conserved','Unnamed']; rows=[]
for ge in big.index:
    gis=np.flatnonzero(gen==ge); n=len(gis); cnt=np.zeros(len(plist)+1,np.int32); 
    for g in gis: u=np.unique(GT[offg[g]:offg[g+1],5]); cnt[u[u>=0]]+=1
    fr_=cnt/n; cat=np.digitize(fr_,[.15,.95]); cat[hyp]=3; cat[-1]=3
    for g in gis:
        x=GT[offg[g]:offg[g+1]]; bp=np.bincount(cat[x[:,5]],weights=x[:,3]-x[:,2],minlength=4); h=hv[offh[g]:offh[g+1]]; o=[np.bincount(cat[h[h[:,1]==r,0]],minlength=4) for r in range(6)]+[np.bincount(cat[h[(h[:,2]>=5)&(h[:,3]>=4),0]],minlength=4)]
        rows.append((ge,g,*bp,*np.concatenate(o)))
GC_=pd.DataFrame(rows,columns=['genus','gi']+['bp_'+l for l in LAB2]+[f'{r}_{l}' for r in RCn for l in LAB2]); GC_['order']=Q.order.values[GC_.gi]; print(len(GC_),(GC_[[ 'bp_'+l for l in LAB2]].sum()/GC_[['bp_'+l for l in LAB2]].sum().sum()).round(3).to_dict())
def mhr(D,r,a,b='Conserved'):  # Mantel-Haenszel rate ratio over genomes
    o1=sum(D[f'{r}_{x}'].values for x in a); b1=sum(D['bp_'+x].values for x in a); o0=D[f'{r}_{b}'].values; b0=D['bp_'+b].values; t=b1+b0; return o1*b0/t,o0*b1/t
rng=np.random.default_rng(5); og=GC_.order.fillna('?').values; uo,oi=np.unique(og,return_inverse=True); W_=rng.multinomial(len(uo),np.ones(len(uo))/len(uo),2000); print(len(uo),'orders')
GR_=[]
for r in RCn:
    for a,l in ((['Rare'],'Rare'),(['Intermediate'],'Intermediate'),(['Unnamed'],'Unnamed'),(['Rare','Intermediate'],'Accessory')):
        x,y=mhr(GC_,r,a); X=np.bincount(oi,x,len(uo)); Y=np.bincount(oi,y,len(uo)); B=(W_@X)/(W_@Y); GR_.append((r,l,sum(GC_[f'{r}_{q}'].sum() for q in a),GC_[f'{r}_Conserved'].sum(),X.sum()/Y.sum(),*np.percentile(B,[2.5,97.5])))
GR_=pd.DataFrame(GR_,columns='rep cls obs obs_cons ratio lo hi'.split()); print(GR_.round(2).to_string()); GR_.to_pickle(N+'/scr/genus_acc.pkl'); GC_.to_pickle(N+'/scr/genus_acc_raw.pkl')
print([open(f'{N}/scr/acc2_{i}.log').read() for i in (0,1)])

# ---- Tabulate conserved against accessory families across genera
def tab(GC_):
    og=GC_.order.fillna('?').values; uo,oi=np.unique(og,return_inverse=True); W_=np.random.default_rng(5).multinomial(len(uo),np.ones(len(uo))/len(uo),2000); out=[]
    for r in RCn:
        for a,l in ((['Rare'],'Rare'),(['Intermediate'],'Intermediate'),(['Unnamed'],'Unnamed'),(['Rare','Intermediate'],'Accessory')):
            x,y=[np.nan_to_num(v) for v in mhr(GC_,r,a)]; X=np.bincount(oi,x,len(uo)); Y=np.bincount(oi,y,len(uo)); B=(W_@X)/(W_@Y); gx=pd.Series(x).groupby(GC_.genus.values).sum(); gy=pd.Series(y).groupby(GC_.genus.values).sum(); ok=(gx+gy)>5; out.append((r,l,int(sum(GC_[f'{r}_{q}'].sum() for q in a)),int(GC_[f'{r}_Conserved'].sum()),X.sum()/Y.sum(),*np.percentile(B,[2.5,97.5]),int(ok.sum()),(gx[ok]>gy[ok]).mean()))
    return pd.DataFrame(out,columns='rep cls obs obs_cons ratio lo hi genera share_up'.split())
GR_=tab(GC_); print(GR_.round(2).to_string()); GR_.to_pickle(N+'/scr/genus_acc.pkl'); nof=GC_[~GC_.genus.str.contains('Streptomyces')]; print(tab(nof)[lambda d:d.cls.isin(['Accessory','Unnamed'])].round(2).to_string())
print([open(f'{N}/scr/acc2_{i}.log').read() for i in (0,1)], [p.poll() for p in P2])
av=set(f[:-7] for f in os.listdir(N+'/fna'))|set(f[:-7] for f in os.listdir(N+'/fna2')); print(sum(Q.index[i] in av for i in GC_.gi), len(av))

# ---- Expected repeats from base composition for each gene group
import agglib as AG
enc=np.full(256,4,np.uint8); enc[list(b'ACGT')]=[0,1,2,3]; enc[list(b'acgt')]=[0,1,2,3]
spec={0:[(1,9)],1:[(1,8)],2:[(2,10),(4,12)],3:[(3,12)],4:[(5,15),(7,21),(8,24)],5:[(6,18),(9,27)],6:[(k,4*k) for k in range(5,10)]}
def expcat(T,bp):
    o=[]
    for r in range(7):
        if r<2: v=AG.expect(T,1,spec[r][0][1],True)[r][0]
        else: v=sum(AG.expect(T,k,L)[0] for k,L in spec[r])
        o.append(float(v)*bp)
    return o
cats={}
Rp0=pd.read_pickle(N+'/Rp0.pkl'); 
use=[(ge,g) for ge,g in zip(GC_.genus,GC_.gi) if Q.index[g] in av]; print(len(use)); EX=[]; t0=time.time(); cache={}
for ge,g in use:
    if ge not in cache:
        gis=np.flatnonzero(gen==ge); cnt=np.zeros(len(plist)+1,np.int32)
        for q in gis: u=np.unique(GT[offg[q]:offg[q+1],5]); cnt[u[u>=0]]+=1
        cat=np.digitize(cnt/len(gis),[.15,.95]); cat[hyp]=3; cat[-1]=3; cache[ge]=cat
    cat=cache[ge]; a=Q.index[g]; reg=[r[0] for r in pickle.load(open(f'{N}/gp/{a}.pk','rb'))[0]]; fn=f'{N}/fna/{a}.fna.gz'; fn=fn if os.path.exists(fn) else f'{N}/fna2/{a}.fna.gz'; S={}
    for x in igzip.open(fn,'rb').read().split(b'>')[1:]: h,s=x.split(b'\n',1); S[h.split()[0].decode()]=enc[np.frombuffer(s.replace(b'\n',b''),np.uint8)]
    x=GT[offg[g]:offg[g+1]]; cc=cat[x[:,5]]; T=np.zeros((4,16),np.int64)
    for ri,nm in enumerate(reg):
        s=S.get(nm); m=x[:,1]==ri
        if s is None or not m.any(): continue
        lab=np.full(len(s)+1,9,np.int8)
        for st_,en_,c_ in zip(x[m,2],x[m,3],cc[m]): lab[st_:en_]=c_
        ok=(s[:-1]<4)&(s[1:]<4)&(lab[:-2]==lab[1:-1])&(lab[:-2]<4) if len(s)>1 else None
        if ok is None: continue
        T+=np.bincount((lab[:-2][ok].astype(int)*16+s[:-1][ok]*4+s[1:][ok]),minlength=64).reshape(4,16)
    bp=GC_.loc[GC_.gi==g,['bp_'+l for l in LAB2]].values[0]
    for c_ in range(4):
        if T[c_].sum()>2000: EX.append((ge,g,c_,bp[c_],*expcat(T[c_].reshape(4,4),bp[c_]),(T[c_].reshape(4,4).sum(1)[[1,2]].sum()/T[c_].sum())))
print(len(EX),time.time()-t0); EX=pd.DataFrame(EX,columns=['genus','gi','cat','bp']+['e%d'%i for i in range(7)]+['gc']); EX.to_pickle(N+'/scr/genus_exp.pkl')
print(EX.groupby('cat').gc.mean(), [open(f'{N}/scr/acc2_{i}.log').read() for i in (0,1)])

# ---- Adjust the accessory-gene test for composition and gene function
E_=EX.pivot(index='gi',columns='cat',values=['e%d'%i for i in range(7)]).fillna(0); Gx=GC_.set_index('gi').loc[E_.index].copy()
def boot(X,Y,order,seed=5):
    og=np.asarray(order.fillna('?')); uo,oi=np.unique(og,return_inverse=True); W_=np.random.default_rng(seed).multinomial(len(uo),np.ones(len(uo))/len(uo),2000); x=np.bincount(oi,X,len(uo)); y=np.bincount(oi,Y,len(uo)); B=(W_@x)/(W_@y); return x.sum()/y.sum(),*np.nanpercentile(B,[2.5,97.5])
out=[]
for i,r in enumerate(RCn):
    for a,l in (([0,1],'Accessory'),([3],'Unnamed')):
        o1=sum(Gx[f'{r}_{LAB2[j]}'].values for j in a); o0=Gx[f'{r}_Conserved'].values
        for how in ('bp','composition'):
            b1=sum(Gx['bp_'+LAB2[j]].values if how=='bp' else E_[(f'e{i}',j)].values for j in a); b0=Gx['bp_Conserved'].values if how=='bp' else E_[(f'e{i}',2)].values; t=b1+b0; out.append((r,l,how,*boot(np.nan_to_num(o1*b0/t),np.nan_to_num(o0*b1/t),Gx.order)))
CA_=pd.DataFrame(out,columns='rep cls how ratio lo hi'.split()); print(CA_.pivot_table(index=['rep','cls'],columns='how',values=['ratio','lo','hi']).round(2).to_string()); CA_.to_pickle(N+'/scr/genus_comp.pkl')
# within the same functional class
CLN=[n for n,_ in genecls.RULES]+['Other named']; ci={n:i for i,n in enumerate(CLN)}; pcl=np.array([ci[genecls.cls(p)] for p in plist]+[ci['Hypothetical or uncharacterized']]); nC=len(CLN); X1={r:np.zeros(len(GC_)) for r in range(7)}; Y1={r:np.zeros(len(GC_)) for r in range(7)}; CB=np.zeros((7,nC,2)); CO_=np.zeros((7,nC,2)); byc={r:np.zeros((len(GC_),nC,2)) for r in (1,5,6)}
j=0; cg={}
for ge,g in zip(GC_.genus,GC_.gi):
    if ge not in cg:
        gis=np.flatnonzero(gen==ge); cnt=np.zeros(len(plist)+1,np.int32)
        for q in gis: u=np.unique(GT[offg[q]:offg[q+1],5]); cnt[u[u>=0]]+=1
        cg={ge:(cnt/len(gis)>=.95).astype(int)}
    con=cg[ge]; x=GT[offg[g]:offg[g+1]]; w=~hyp[x[:,5]]; bp=np.bincount(pcl[x[w,5]]*2+con[x[w,5]],weights=(x[w,3]-x[w,2]),minlength=nC*2).reshape(nC,2); h=hv[offh[g]:offh[g+1]]; h=h[~hyp[h[:,0]]]
    for r in range(7):
        s=(h[:,1]==r) if r<6 else ((h[:,2]>=5)&(h[:,3]>=4)); o=np.bincount(pcl[h[s,0]]*2+con[h[s,0]],minlength=nC*2).reshape(nC,2); t=np.maximum(bp.sum(1),1); a_,b_=o[:,0]*bp[:,1]/t,o[:,1]*bp[:,0]/t; X1[r][j]=a_.sum(); Y1[r][j]=b_.sum()
        if r in byc: byc[r][j,:,0]=a_; byc[r][j,:,1]=b_
    j+=1
CW=pd.DataFrame([(RCn[r],*boot(X1[r],Y1[r],GC_.order)) for r in range(7)],columns='rep ratio lo hi'.split()); print('within class'); print(CW.round(2).to_string()); 
bc=[(RCn[r],CLN[k],byc[r][:,k,0].sum(),byc[r][:,k,1].sum(),*boot(byc[r][:,k,0],byc[r][:,k,1],GC_.order)) for r in byc for k in range(nC) if byc[r][:,k].sum()>30]; print(pd.DataFrame(bc,columns='rep cls x y ratio lo hi'.split()).round(2).query('rep=="Array"').to_string()); CW.to_pickle(N+'/scr/genus_class.pkl')
print(open(N+'/scr/acc2_0.log').read(),open(N+'/scr/acc2_1.log').read())

# ---- Combine core and accessory results over the twelve species
while any(p.poll() is None for p in P2): time.sleep(1)
print(open(N+'/scr/acc2_0.log').read()[-200:],open(N+'/scr/acc2_1.log').read()[-200:])
rng=np.random.default_rng(8); SPR=[]; CLB={}; VL=[]; spk={0:[(1,9)],1:[(1,8)],2:[(2,10),(4,12)],3:[(3,12)],4:[(5,15),(7,21),(8,24)],5:[(6,18),(9,27)],6:[(k,4*k) for k in range(5,10)]}
for c in CASES:
    d=pickle.load(open(f"{N}/scr/acc_{c.replace(' ','_')}.pkl",'rb')); R_,cl,T=d['R'],d['cl'],d['T']; n=d['st']['n']; nk=len(d['f']); m=cl>=0; bp=np.bincount(cl[m],weights=(R_[m,3]-R_[m,2]),minlength=nk); q=rcl(T); g=T.cl2.values if (T.cl2.values>=-1).all() else None; g=np.where(T.g.values>=0,cl[np.maximum(T.g.values,0)],-1); arr=(T.k.values>=5)&(T.cp.values>=4); gi=T.gi.values; sub=set(d['exp'].asm); subi=np.isin(gi,[d['asms'].index(a) for a in sub])
    grp={'80':np.arange(nk),'50':d['m50']}
    for nm,f in (('80',d['f']),('50',d['f50'])):
        core=f>=.95
        for r in range(7):
            mm_=(g>=0)&((q==r) if r<6 else arr); o=np.bincount(g[mm_],minlength=nk).astype(float); a1,b1,a0,b0=o[~core].sum(),bp[~core].sum(),o[core].sum(),bp[core].sum(); ra=(a1/b1)/(a0/b0) if a0 and a1 else np.nan
            # intervals: resample gene families
            G_=grp[nm]; ng=G_.max()+1; oo=np.bincount(G_,o,ng); bb=np.bincount(G_,bp,ng); cc=np.bincount(G_,core,ng)>0; ia,ic=np.flatnonzero(~cc&(bb>0)),np.flatnonzero(cc&(bb>0)); B=[]
            for _ in range(400): x=rng.choice(ia,len(ia)); y=rng.choice(ic,len(ic)); den=(oo[y].sum()/bb[y].sum()); B.append((oo[x].sum()/bb[x].sum())/den if den else np.nan)
            e=d['exp']; e=e[e.clus==nm]; ea,ec=[sum(sum(x[z] if isinstance(x[z],float) else x[z][r] for z in spk[r]) for x in e.ex[e.cls==l]) for l in ('Accessory','Core')]; s=mm_&subi; oa,oc=(~core[g[s]]).sum(),core[g[s]].sum(); adj=(oa/ea)/(oc/ec) if oc else np.nan; bs=e.groupby('cls').bp.sum(); raw=(oa/bs['Accessory'])/(oc/bs['Core']) if oc else np.nan
            SPR.append((c,nm,RCn[r],a1/n,a0/n,ra,*np.nanpercentile(B,[2.5,97.5]),(~core&(bp>0)).sum(),core.sum(),b1/(b1+b0),raw,adj,oa,oc))
    L_=d['L'].copy(); L_=L_[(L_.ins>=.3)&(L_.clu>=0)]; L_['core']=d['f'][L_.clu.values]>=.95; L_['core50']=d['f50'][L_.clu.values]>=.95; L_['case']=c; VL.append(L_)
SPR=pd.DataFrame(SPR,columns='case clus rep acc_per_genome core_per_genome ratio lo hi acc_clusters core_clusters acc_share raw12 adj12 oa oc'.split()); VL=pd.concat(VL); SPR.to_pickle(N+'/scr/species_acc.pkl'); VL.to_pickle(N+'/scr/species_var.pkl')
for nm in ('80','50'): print(nm); print(SPR[SPR.clus==nm].pivot(index='case',columns='rep',values='ratio')[RCn].round(2).to_string())
print(SPR[(SPR.rep=='Array')].round(2).to_string()); print(SPR[(SPR.clus=='80')].pivot(index='case',columns='rep',values='adj12')[RCn].round(2).to_string())
def gm(x): x=np.log(x.replace(0,np.nan).dropna()); r=np.random.default_rng(1); B=[r.choice(x,len(x)).mean() for _ in range(4000)]; return np.exp([x.mean(),*np.percentile(B,[2.5,97.5])]).round(2),len(x),int((x>0).sum())
for nm in ('80','50'):
    for r in RCn: z_=SPR[(SPR.clus==nm)&(SPR.rep==r)]; print(nm,r,gm(z_.ratio),'adj',gm(z_.adj12))

# ---- Compare variation of repeats in core and accessory genes
VL['var']=VL.alleles>1; VL['lb']=np.minimum(np.round(VL['mean']).astype(int),12); VL['kk']=VL.k
def mhodds(D,col='core50',y='var'):
    a=b=0
    for _,g in D.groupby(['case','c','lb']):
        n=len(g); A=((~g[col])&g[y]).sum(); B=((~g[col])&~g[y]).sum(); C=(g[col]&g[y]).sum(); E=(g[col]&~g[y]).sum(); a+=A*E/n; b+=B*C/n
    return a/b
print(VL.groupby(['core50']).agg(n=('var','size'),v=('var','mean'))); print(VL.pivot_table(index='case',columns='core50',values='var',aggfunc=['size','mean']).round(3).to_string())
r=np.random.default_rng(2)
for col in ('core50','core'):
    cs=VL.case.unique(); parts={c:g for c,g in VL.groupby('case')}; B=[]
    for _ in range(400): B.append(mhodds(pd.concat([parts[c].iloc[r.integers(0,len(parts[c]),len(parts[c]))] for c in cs]),col))
    print(col,round(mhodds(VL,col),2),np.percentile(B,[2.5,97.5]).round(2)); 
cn=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit']; VR=[]
for cidx in range(6):
    g=VL[VL.c==cidx]; o=mhodds(g); B=[mhodds(g.iloc[r.integers(0,len(g),len(g))]) for _ in range(300)]; t=g.groupby('core50')['var'].agg(['size','sum','mean']); VR.append((cn[cidx],int(t.loc[False,'size']),int(t.loc[False,'sum']),int(t.loc[True,'size']),int(t.loc[True,'sum']),o,*np.percentile(B,[2.5,97.5]))); 
VR=pd.DataFrame(VR,columns='rep acc_loci acc_var core_loci core_var or_ lo hi'.split()); print(VR.round(2).to_string())
s=VL[VL.switch.notna()]; print('switch tested',len(s),(s.switch>=.8).sum(),'by core50',pd.crosstab(s.core50,s.switch>=.8).to_string()); s8=s[s.switch>=.8]; ash=SPR[(SPR.clus=='50')&(SPR.rep=='Array')].set_index('case').acc_share; exp_=(s8.groupby('case').size()*ash).sum(); print('switched in accessory',(~s8.core50).sum(),'expected by coding length',round(exp_,1)); 
sv=VL[VL['var']]; e2=(sv.groupby('case').size()*ash).sum(); print('variable loci accessory',(~sv.core50).sum(),len(sv),'expected',round(e2,1)); B=[]; 
for _ in range(2000):
    cs=r.choice(VL.case.unique(),12); x=sum((~s8[s8.case==c].core50).sum() for c in cs); y=sum((s8.case==c).sum()*ash[c] for c in cs); x2=sum((~sv[sv.case==c].core50).sum() for c in cs); y2=sum((sv.case==c).sum()*ash[c] for c in cs); B.append((x/y,x2/y2))
print(np.percentile(B,[2.5,97.5],axis=0).round(2),(~s8.core50).sum()/exp_,(~sv.core50).sum()/e2)
x=SPR[(SPR.clus=='50')&(SPR.rep=='Array')]; print('share of in-gene arrays in accessory genes: median',(x.acc_per_genome/(x.acc_per_genome+x.core_per_genome)).describe().round(2).to_dict(),'acc coding share',x.acc_share.describe().round(3).to_dict())
VR.to_pickle(N+'/scr/species_var_or.pkl')

# ---- Finish the core and accessory summary
VL=VL.reset_index(drop=True); s=VL[VL.switch.notna()]; s8=s[s.switch>=.8]; sv=VL[VL['var']]; print(len(s),len(s8),pd.crosstab(s.core50,s.switch>=.8).to_string())
x=SPR[(SPR.clus=='50')&(SPR.rep=='Array')].set_index('case'); ash=x.acc_share; r=np.random.default_rng(2); B=[]; T8=s8.groupby('case').core50.agg(['size','sum']); T8['acc']=T8['size']-T8['sum']; TV=sv.groupby('case').core50.agg(['size','sum']); TV['acc']=TV['size']-TV['sum']; T8=T8.reindex(CASES).fillna(0); TV=TV.reindex(CASES).fillna(0); a_=ash.reindex(CASES).values
f_=lambda T,i:(T.acc.values[i].sum(),T['size'].values[i].sum(),(T['size'].values[i]*a_[i]).sum()); al_=np.arange(12)
for nm,T in (('switched',T8),('variable',TV)): o,n,e=f_(T,al_); B=[(lambda q:q[0]/q[2])(f_(T,r.integers(0,12,12))) for _ in range(4000)]; print(nm,o,n,round(o/n,3),'expected',round(e,1),round(o/e,2),np.percentile(B,[2.5,97.5]).round(2))
sh_=x.acc_per_genome/(x.acc_per_genome+x.core_per_genome); print('share arrays in accessory',sh_.round(2).to_dict(),'median',sh_.median().round(3),'coding share median',ash.median().round(3),ash.min(),ash.max())
R1=pd.read_pickle(N+'/scr/repair_reg.pkl'); print(len(genes_), len(set(R1.gene)))
pickle.dump(dict(var=VR if 'VR' in globals() and hasattr(VR,'columns') else pd.DataFrame(VR,columns='rep acc_loci acc_var core_loci core_var or_ lo hi'.split()),T8=T8,TV=TV,ash=ash,or_all=(1.79,1.47,2.13)),open(N+'/scr/acc_final.pkl','wb'))
print(sh(f'cd {MS}; ls; wc -w main_new_top.md main_new_mid.md')); print([k for k in _ if False])
