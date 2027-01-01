# Twelve species: tract matching, gene switching and mixed models (Fig. 5a-c, Supplementary Figs. 7 and 25)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.
# Run src/cases.py on the downloaded annotation and protein files between the first and second part.

# ---- Choose twelve case-study species and start fetching annotations and proteins for up to 200 finished genomes each

CASES={'Burkholderia pseudomallei group':['Burkholderia mallei'],'Xanthomonas oryzae':['Xanthomonas oryzae'],'Xylella fastidiosa':['Xylella fastidiosa'],'Yersinia pestis':['Yersinia pestis'],'Neisseria meningitidis':['Neisseria meningitidis'],'Neisseria gonorrhoeae':['Neisseria gonorrhoeae'],'Helicobacter pylori':['Helicobacter pylori','Helicobacter pylori_C','ncbi:210'],'Haemophilus influenzae':['Haemophilus influenzae','ncbi:727'],'Campylobacter jejuni':['Campylobacter_D jejuni'],'Pseudomonas aeruginosa':['Pseudomonas aeruginosa'],'Mycobacterium tuberculosis':['Mycobacterium tuberculosis'],'Escherichia coli':['Escherichia coli']}
rng=np.random.default_rng(7); rows=[]
for s,sp in CASES.items():
    i=np.array(sorted(FT.index[FT.spid.isin(sp)])); i=i[CG.reindex(i).ftp_path.astype(str).str.startswith('http').values]; k=rng.choice(i,min(200,len(i)),replace=False); rows+=[(s,a) for a in k]
CS=pd.DataFrame(rows,columns=['case','asm']); CS['ftp']=CG.ftp_path.reindex(CS.asm).values; CS['org']=CG.organism_name.reindex(CS.asm).values; CS['strain']=CG.infraspecific_name.reindex(CS.asm).values
print(CS.groupby('case').org.agg(['size','nunique',lambda x:x.value_counts().index[:3].tolist()]).to_string())
os.makedirs(N+'/case',exist_ok=True); CS.to_pickle(N+'/case/CS.pkl')
json.dump([(a+x,'%s/%s_genomic%s'%(b_(p)+('.gff.gz',)) if x=='.gff.gz' else '%s/%s_protein%s'%(b_(p)+('.faa.gz',))) for a,p in zip(CS.asm,CS.ftp) for x in('.gff.gz','.faa.gz')],open(N+'/case/list.json','w'))
open(N+'/src/fetch.py','w').write('''# fetches a list of files [name, url] at a fixed request rate
import sys,os,time,json,threading,urllib.request,concurrent.futures as cf
OUT=sys.argv[1]; RATE=float(sys.argv[2]); L=[(a,u) for a,u in json.load(open(OUT+'/list.json')) if not os.path.exists(f'{OUT}/{a}')]; t0=time.time(); lock=threading.Lock(); nxt=[t0]; st=[0,0]
def go(x):
    a,u=x
    for k in range(5):
        with lock: nxt[0]=max(nxt[0]+1/RATE,time.time()); w=nxt[0]-time.time()
        if w>0: time.sleep(w)
        try:
            with urllib.request.urlopen(u,timeout=60) as r: b=r.read()
            open(f'{OUT}/{a}.tmp','wb').write(b); os.replace(f'{OUT}/{a}.tmp',f'{OUT}/{a}'); break
        except Exception as e:
            if getattr(e,'code',0)==404: print(a,404,flush=True); break
            time.sleep(2*(k+1))
    else: st[1]+=1; return
    st[0]+=1
    if st[0]%500==0: print(st,len(L),round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(6) as ex: list(ex.map(go,L))
print('DONE',st,flush=True)
''')
subprocess.Popen(f'setsid nohup {sys.executable} {N}/src/fetch.py {N}/case 6 > {N}/case.log 2>&1 &',shell=True); time.sleep(8)
print(len(os.listdir(N+'/case')),len(os.listdir(N+'/win')),open(N+'/win.log').read())
R0=pd.read_pickle(N+'/R0.pkl'); print(R0.shape,R0.columns.tolist()); 


# ---- Match repeat tracts between strains and find genes switched by unit number, first for N. meningitidis

open(N+'/src/caselib.py','w').write(r'''# case-study analysis: tract matching between strains, gene switching, kinship and mixed models
import numpy as np,pandas as pd,pickle,collections
from scipy import stats,optimize
import cases,genecls
def tracts(N,rep,asms):  # rep: replicon table with vol,i,asm,acc -> one row per tract
    out=[]; ai={a:i for i,a in enumerate(asms)}
    for v,g in rep.groupby('vol'):
        z=np.load(f'{N}/bulk/{v}.npz'); r=z['h_rec']; o=np.argsort(r,kind='stable'); rs=r[o]; H={c:z['h_'+c] for c in('start','len','k','copies','unit','up','dn')}
        for a,acc,i in zip(g.asm,g.acc,g.i):
            q=o[np.searchsorted(rs,i):np.searchsorted(rs,i,'right')]
            if len(q): key,fl=cases.locus_key(H['k'][q],H['up'][q],H['dn'][q]); out.append(pd.DataFrame({'gi':ai[a],'acc':acc,'st':H['start'][q],'ln':H['len'][q],'k':H['k'][q],'cp':H['copies'][q],'unit':H['unit'][q],'key':key}))
    return pd.concat(out,ignore_index=True)
def useq(u,k): return ''.join('ACGT'[(int(u)>>(2*(k-1-j)))&3] for j in range(k))
def rc(s): return s[::-1].translate(str.maketrans('ACGT','TGCA'))
def canon(s): r=[x[i:]+x[:i] for x in (s,rc(s)) for i in range(len(s))]; return min(r)
def cls_(k,b): return np.where(k==1,np.where((b==1)|(b==2),1,0),np.where(np.isin(k,(2,4)),2,np.where(k==3,3,np.where(np.isin(k,(5,7,8)),4,5))))
def place(T,d):  # which gene holds each tract, or its two neighbours
    R=d['R']; regs=d['regs']; g=np.full(len(T),-1); up=np.full(len(T),-1); dn=np.full(len(T),-1); off=np.searchsorted(R[:,0],np.arange(len(regs)+1))
    for (gi,acc),q in T.groupby(['gi','acc'],sort=False).indices.items():
        ri=[r[0] for r in regs[gi]]; 
        if acc not in ri: continue
        x=np.arange(off[gi],off[gi+1]); x=x[R[x,1]==ri.index(acc)]
        if not len(x): continue
        x=x[np.argsort(R[x,2],kind='stable')]; s,e=R[x,2],R[x,3]; st=T.st.values[q]; en=st+T.ln.values[q]; j=np.searchsorted(s,st,'right')-1
        for t in (0,1,2):
            jj=j-t; ok=(jj>=0)&(g[q]<0); w=np.where(jj>=0,jj,0); ok&=(e[w]>=en); g[q[ok]]=x[w[ok]]
        up[q]=np.where(j>=0,x[np.maximum(j,0)],-1); dn[q]=np.where(j+1<len(x),x[np.minimum(j+1,len(x)-1)],-1)
    return g,up,dn
def kin(d,minf=.95):
    R=d['R']; n=len(d['asms']); m=R[:,5]>=0; C=np.zeros((n,d['nclu']),np.int16); np.add.at(C,(R[m,0],R[m,5]),1); P=C>0; core=np.flatnonzero(((C==1).mean(0)>=minf)); ix=-np.ones(d['nclu'],int); ix[core]=np.arange(len(core)); A=np.full((n,len(core)),-1,np.int32); w=m&(ix[np.maximum(R[:,5],0)]>=0); A[R[w,0],ix[R[w,5]]]=d['pid'][w]
    S=np.zeros((n,n)); 
    for i in range(n): ok=(A[i]>=0)&(A>=0); S[i]=((A==A[i])&ok).sum(1)/np.maximum(ok.sum(1),1)
    return P,C,core,S
def center(S): J=np.eye(len(S))-1/len(S); K=J@S@J; return K/(np.trace(K)/(len(S)-1))
def lmm(y,X,G,K):  # y on each column of G with covariates X and kinship K; variance ratio fixed at its value without G
    n=len(y); w,U=np.linalg.eigh(K); w=np.maximum(w,0); Y=U.T@y; Xr=U.T@X
    def nll(h):
        v=h*w+(1-h); XV=Xr/v[:,None]; A=Xr.T@XV; b=np.linalg.solve(A,XV.T@Y); r=Y-Xr@b; return .5*(np.log(v).sum()+np.linalg.slogdet(A)[1]+(n-X.shape[1])*np.log((r**2/v).sum()))
    hs=np.r_[0,np.linspace(.02,.99,40)]; h=hs[np.argmin([nll(x) for x in hs])]; sv=1/np.sqrt(h*w+(1-h)); q,_=np.linalg.qr(Xr*sv[:,None]); ys=Y*sv; ys=ys-q@(q.T@ys)
    Gs=(U.T@G)*sv[:,None]; Gs=Gs-q@(q.T@Gs); xx=(Gs**2).sum(0); b=Gs.T@ys/np.maximum(xx,1e-12); df=n-X.shape[1]-1; rs=(ys**2).sum()-b**2*xx; se=np.sqrt(np.maximum(rs,1e-12)/df/np.maximum(xx,1e-12)); return b,se,2*stats.t.sf(abs(b/se),df),h
''')
import cases,caselib as CL; importlib.reload(cases); importlib.reload(CL)
CS=pd.read_pickle(N+'/case/CS.pkl'); 
def load(case):
    d=pickle.load(open(f"{N}/case/out_{case.replace(' ','_')}.pk",'rb')); T=CL.tracts(N,Rp0[Rp0.asm.isin(d['asms'])][['vol','i','asm','acc']],d['asms']); T['g'],T['ug'],T['dg']=CL.place(T,d); T['c']=CL.cls_(T.k.values,T.unit.values&3); T['val']=np.where(T.k==1,T.ln,T.cp); return d,T
def loci(d,T,minf=.2,minn=10):
    n=len(d['asms']); dup=T.duplicated(['gi','key'],keep=False); bad=T[dup].groupby('key').gi.nunique(); bad=set(bad.index[bad>.02*n]); U=T[~dup&~T.key.isin(bad)]; c=U.groupby('key').gi.size(); U=U[U.key.isin(c.index[c>=max(minn,minf*n)])]; R=d['R']; 
    U=U.assign(ins=U.g>=0,ps=np.where(U.g>=0,R[np.maximum(U.g,0),6],0),clu=np.where(U.g>=0,R[np.maximum(U.g,0),5],-1),prod=np.where(U.g>=0,d['prod'][np.maximum(U.g,0)],'')); rows=[]
    for key,q in U.groupby('key'):
        v=q.val.values; k=int(q.k.iloc[0]); vc=collections.Counter(v); rng_=(int(v.min()),int(v.max())); ins=q.ins.mean(); on=q.ins&(q.ps==0); nm=sym='' ; clu=-1
        if ins>=.3:
            qq=q[on] if on.any() else q[q.ins]; nm=qq['prod'].mode().iloc[0]; clu=int(qq.clu.mode().iloc[0]); s_=[x for x in d['gsym'][qq.g.values] if x]; sym=collections.Counter(s_).most_common(1)[0][0] if s_ else ''
        fr=(q.ln.values)%3; sw=np.nan; onf=np.nan; nf=0
        if ins>=.3 and len(vc)>1 and k%3:
            t=pd.DataFrame({'f':fr,'on':on.values}).groupby('f').on.agg(['mean','size']); t=t[t['size']>=3]; nf=len(t); 
            if nf>=2: sw=t['mean'].max()-t['mean'].min(); onf=on.mean()
        u=collections.Counter(CL.canon(CL.useq(a,k)) for a in q.unit.values[:20]).most_common(1)[0][0]
        rows.append((key,k,int(q.c.iloc[0]),u,len(q),len(vc),max(vc.values())/len(q),*rng_,float(np.mean(v)),ins,nm,sym,clu,sw,onf,int(np.median(q.st)),float(np.median(q.ln))))
    return pd.DataFrame(rows,columns='key k c unit n alleles top mn mx mean ins prod gene clu switch on pos ln'.split()),U
t0=time.time(); d,T=load('Neisseria meningitidis'); L_,U_=loci(d,T); print(round(time.time()-t0),len(T),len(L_),(L_.alleles>1).sum()); print(L_.groupby('c').agg(loci=('k','size'),poly=('alleles',lambda x:(x>1).sum()),ins=('ins','mean')).to_string())
x=L_[(L_.alleles>1)&(L_.ins>=.3)].sort_values('alleles',ascending=False); print(x[['k','unit','n','alleles','mn','mx','ins','prod','gene','switch','on']].head(45).round(2).to_string())


# ---- Tighten the within-species test: rank-normalised outcomes, and only genes gained or lost at least five times on the strain tree

open(N+'/src/caselib.py','a').write(r'''
from scipy.cluster import hierarchy as hc
from scipy.spatial.distance import squareform
def tree(S): D=1-(S+S.T)/2; np.fill_diagonal(D,0); return hc.linkage(squareform(np.maximum(D,0),checks=False),'average')
def changes(Z,G):  # Fitch parsimony: smallest number of gains and losses for each column of a 0/1 matrix
    n=len(G); A=np.zeros((2*n-1,G.shape[1]),np.uint8); A[:n]=np.where(G>0,2,1); c=np.zeros(G.shape[1],int)
    for i,(a,b) in enumerate(Z[:,:2].astype(int)): x=A[a]&A[b]; e=x==0; c+=e; A[n+i]=np.where(e,A[a]|A[b],x)
    return c
def rint(y): r=stats.rankdata(y); return stats.norm.ppf((r-.5)/len(y))
''')
importlib.reload(CL)
MMR={'mutS':r'DNA mismatch repair protein MutS$','mutL':r'DNA mismatch repair (protein|endonuclease) MutL|DNA mismatch repair endonuclease MutL','mutH':r'mismatch repair endonuclease MutH','uvrD':r'DNA helicase II|UvrD','recA':r'recombinase RecA','dam':r'Dam family site-specific DNA-\(adenine|DNA adenine methylase'}
def pheno(d,T,L_,U_):
    n=len(d['asms']); nl=lambda m:np.bincount(T.gi.values[m],minlength=n).astype(float); Y={'Number of arrays':np.log2(nl((T.k>=5)&(T.cp>=4))+1),'Number of G/C tracts':np.log2(nl(T.c==1)+1)}
    pol=L_[L_.alleles>1].set_index('key'); Z=U_[U_.key.isin(pol.index)].copy(); Z['z']=(Z.val-Z.groupby('key').val.transform('mean'))/Z.groupby('key').val.transform('std')
    for nm,m in (('Units, 1–4 bp repeats',Z.k<=4),('Units, 5–9 bp repeats',Z.k>=5)):
        q=Z[m]; g=q.groupby('gi').z.agg(['mean','size']).reindex(range(n)); ok=g['size']>=max(5,.3*q.key.nunique())
        if q.key.nunique()>=8 and ok.sum()>=40: Y[nm]=np.where(ok,g['mean'],np.nan)
    return Y
def assoc(case,d,T,L_,U_,mc=5):
    P,C,core,S=CL.kin(d); Z_=CL.tree(S); mb=np.array([sum(r[1] for r in g) for g in d['regs']])/1e6; Y=pheno(d,T,L_,U_); f=P.mean(0); acc=np.flatnonzero((f>=.05)&(f<=.95)); _,inv,cnt=np.unique(np.packbits(P[:,acc],0),axis=1,return_inverse=True,return_counts=True); inv=inv.ravel(); first=np.unique(inv,return_index=True)[1]; G=P[:,acc[first]].astype(float); ch=CL.changes(Z_,G); keep=ch>=mc
    cl=np.array([genecls.cls(d['cname'].get(k,'')) for k in range(d['nclu'])]); out=[];sm=[]
    for nm,y in Y.items():
        ok=np.isfinite(y); 
        if np.unique(y[ok]).size<4: continue
        K=CL.center(S[np.ix_(ok,ok)]); y0=CL.rint(y[ok]); lg=np.log2(mb[ok]); X=np.column_stack([np.ones(ok.sum()),(lg-lg.mean())/lg.std()]); fr=G[ok].mean(0); u=np.flatnonzero(keep&(fr>.04)&(fr<.96)); b,se,p,h=CL.lmm(y0,X,G[ok][:,u],K); zz_=stats.norm.isf(np.maximum(p,1e-300)/2); lam=np.median(zz_**2)/.4549; pg=2*stats.norm.sf(zz_/np.sqrt(max(lam,1))); o=pd.DataFrame(dict(case=case,outcome=nm,rep=acc[first][u],ngenes=cnt[u],changes=ch[u],freq=fr[u],b=b,se=se,p=p,pg=pg,q=bh(pg))); out.append(o)
        cc=np.stack([np.log2(1+C[:,cl==c].sum(1)) for c in CLSN],1)[ok].astype(float); cz=(cc-cc.mean(0))/np.maximum(cc.std(0),1e-9); bb,ss,pp,_=CL.lmm(y0,X[:,:1],np.column_stack([cz,X[:,1]]),K); sm.append(pd.DataFrame(dict(case=case,outcome=nm,pred=CLSN+['Genome size'],b=bb,se=ss,p=pp,n=ok.sum(),h2=h,infl=lam,tested=len(u))))
    o=pd.concat(out,ignore_index=True); o['name']=[d['cname'].get(k,'') for k in o.rep]; return o,pd.concat(sm,ignore_index=True),dict(P=P,core=core,S=S,Y=Y,mb=mb,cl=cl,Z=Z_)
def go_all(show=6):
    for c in CASES:
        if c in DONE or not os.path.exists(f"{N}/case/out_{c.replace(' ','_')}.pk"): continue
        d,T,L_,U_,o,s,x=run_one(c); DONE[c]=(L_,o,s,len(x['core']),x['P'].shape); p=L_.alleles>1; print(f"=== {c}: strains {len(d['asms'])}, clusters {d['nclu']}, core {len(x['core'])}, loci {len(L_)}, variable {p.sum()}, in genes {(p&(L_.ins>=.3)).sum()}, switches {(L_.switch>=.8).sum()}"); 
        q=o[o.q<.05].sort_values('p').groupby('outcome').head(show); print(q[['outcome','name','changes','freq','b','p','q']].round(4).to_string(index=False,header=False) if len(q) else 'none'); print(s.groupby('outcome')[['h2','infl','tested']].first().round(2).T.to_string()); print(s[s.p<.01][['outcome','pred','b','p']].round(3).to_string(index=False,header=False))
DONE={}; go_all()


# ---- Test repair genes and nearby accessory genes against unit number within species

def cis_mmr(c):
    a=pickle.load(open(f"{N}/case/an_{c.replace(' ','_')}.pk",'rb')); d=pickle.load(open(f"{N}/case/out_{c.replace(' ','_')}.pk",'rb')); L_,U_,P,S,Zt=a['L'],a['U'],a['P'],a['S'],a['Z']; n=len(P); R=d['R']; f=P.mean(0); names=[d['cname'].get(k,'') for k in range(d['nclu'])]; mm=[]
    for g,rx in MMR.items():
        ks=[k for k in range(d['nclu']) if re.search(rx,names[k])]; 
        if not ks: continue
        x=P[:,ks].any(1).astype(float); mm.append((c,g,x.mean(),int(CL.changes(Zt,x[:,None])[0]),len(ks)))
        if .02<x.mean()<.98:
            for nm,y in a['Y'].items():
                ok=np.isfinite(y); 
                if x[ok].std()==0: continue
                b,se,p,h=CL.lmm(CL.rint(y[ok]),np.ones((ok.sum(),1)),x[ok][:,None],CL.center(S[np.ix_(ok,ok)])); mm.append((c,g,nm,b[0],se[0],p[0]))
    # nearby genes: accessory clusters within 5 kb of a variable locus, tested against its unit number
    pol=L_[(L_.alleles>1)&(L_.top<.95)]; U2_=U_[U_.key.isin(pol.key)&(U_.ug>=0)]; ch=CL.changes(Zt,P.astype(float)); acc=(f>=.05)&(f<=.95)&(ch>=3); res=[]; 
    for key,q in U2_.groupby('key'):
        cand=collections.Counter(); gs_c=q.g.values[q.g.values>=0]; own=set(R[gs_c,5])
        for ug,g in zip(q.ug.values,q.gi.values):
            w=slice(max(ug-5,0),ug+7); r=R[w]; r=r[(r[:,0]==g)&(r[:,5]>=0)]; cand.update(set(r[acc[np.maximum(r[:,5],0)],5]))
        ks=[k for k,v in cand.items() if k not in own and v>=3]
        if not ks or len(q)<20: continue
        i=q.gi.values; G=P[np.ix_(i,ks)].astype(float); m=(G.mean(0)>.05)&(G.mean(0)<.95); 
        if not m.any(): continue
        y=CL.rint(q.val.values.astype(float)); 
        if np.unique(y).size<2: continue
        b,se,p,h=CL.lmm(y,np.ones((len(y),1)),G[:,m],CL.center(S[np.ix_(i,i)])); 
        for k,b1,p1 in zip(np.array(ks)[m],b,p): res.append((c,key,int(q.k.iloc[0]),k,names[k],b1,p1))
    return mm,pd.DataFrame(res,columns='case key k clu name b p'.split())
MM_=[];CI=[]
for c in DONE: m,r=cis_mmr(c); MM_+=m; r['q']=bh(r.p) if len(r) else []; CI.append(r)
CI_=pd.concat(CI); print('cis tests',len(CI_),'loci',CI_.key.nunique(),'q<.05',(CI_.q<.05).sum(),(CI_[CI_.q<.05].key.nunique())); print(CI_[CI_.q<.05].sort_values('p').groupby('case').head(3)[['case','k','name','b','q']].round(3).to_string(index=False,header=False))
print(pd.DataFrame([m for m in MM_ if len(m)==5],columns='case gene share changes clusters'.split()).pivot(index='case',columns='gene',values='share').round(3).to_string()); print(pd.DataFrame([m for m in MM_ if len(m)==6],columns='case gene outcome b se p'.split()).round(3).query('p<.2').to_string())
print(subprocess.run(f'tail -1 {N}/case.log; tail -3 {N}/cases_run.log',shell=True,capture_output=True,text=True).stdout)


# ---- Finish the case-study species and combine results over all twelve

while not os.path.exists(N+'/case/out_Escherichia_coli.pk'): time.sleep(3)
time.sleep(2); go_all(3)
sm=pd.concat([DONE[c][2] for c in CASES]); MT=pd.DataFrame([(o_,p_,*rem(g.b.values,g.se.values),int((g.b>0).sum())) for (o_,p_),g in sm.groupby(['outcome','pred'])],columns='outcome pred b lo hi p k pos'.split()); print(MT.round(4).to_string())
AO=pd.concat([DONE[c][1] for c in CASES]); print(AO.groupby('outcome').agg(tests=('p','size'),sig=('q',lambda x:(x<.05).sum()),sp=('case','nunique')).to_string()); print(AO[AO.q<.05].groupby(['outcome','case']).size().to_string())
MM_=[];CI=[]
for c in CASES: m,r=cis_mmr(c); MM_+=m; r['q']=bh(r.p) if len(r) else []; CI.append(r)
CI_=pd.concat(CI); print('cis tests',len(CI_),'loci',CI_[['case','key']].drop_duplicates().shape[0],'sig loci',CI_[CI_.q<.05][['case','key']].drop_duplicates().shape[0])
MP=pd.DataFrame([m for m in MM_ if len(m)==5],columns='case gene share changes clusters'.split()); ME=pd.DataFrame([m for m in MM_ if len(m)==6],columns='case gene outcome b se p'.split()); print(MP.pivot(index='case',columns='gene',values='share').round(3).to_string()); print(MP[MP.share<1][['case','gene','changes']].T.to_string())
print(ME[ME.gene.isin(['mutS','mutL'])].round(4).to_string()); 
pickle.dump((DONE,MT,AO,CI_,MP,ME),open(N+'/case/summary.pkl','wb'))


# ---- Check the within-species result: false-positive rate, arrays near toxin–antitoxin genes left out, switching by reading frame, and gene classes of variable repeats

rng=np.random.default_rng(11); fp=[]; ex=[]; CO=[]; SW=[]; ENR=[]
for c in CASES:
    k_=c.replace(' ','_'); a=pickle.load(open(f"{N}/case/an_{k_}.pk",'rb')); d=pickle.load(open(f"{N}/case/out_{k_}.pk",'rb')); L_,T,P,S,cl,mb,U_=a['L'],a['T'],a['P'],a['S'],a['cl'],a['mb'],a['U']; R=d['R']; n=len(P); K=CL.center(S); C=np.zeros((n,d['nclu'])); m=R[:,5]>=0; np.add.at(C,(R[m,0],R[m,5]),1)
    lg=np.log2(mb); gsz=(lg-lg.mean())/lg.std(); cc=np.stack([np.log2(1+C[:,cl==x].sum(1)) for x in CLSN],1); cz=np.column_stack([(cc-cc.mean(0))/np.maximum(cc.std(0),1e-9),gsz]); w,Uu=np.linalg.eigh(K); w=np.maximum(w,0); hz=DONE[c][2].groupby('outcome').h2.first().mean()
    for r in range(100): y=Uu@(rng.normal(size=n)*np.sqrt(hz*w+1-hz)); b,se,p,h=CL.lmm(y,np.ones((n,1)),cz,K); fp.append(p<.05)
    # arrays away from toxin-antitoxin genes
    ta=np.isin(np.where(R[:,5]>=0,cl[np.maximum(R[:,5],0)],''),['Toxin-antitoxin']); ar=(T.k>=5)&(T.cp>=4); near=np.zeros(len(T),bool)
    for col in ('g','ug','dg'): near|=np.where(T[col]>=0,ta[np.maximum(T[col],0)],False)
    ya=np.bincount(T.gi[ar&~near],minlength=n); 
    if ya.std()>0 and np.unique(ya).size>=4: b,se,p,h=CL.lmm(CL.rint(ya.astype(float)),np.ones((n,1)),cz,K); ex.append((c,b[1],se[1],b[4],se[4],int((ar&near).sum()),int(ar.sum())))
    # functional class and core/accessory status of variable tracts in genes
    f=P.mean(0); g=L_[(L_.ins>=.3)&(L_.clu>=0)].copy(); g['cls']=cl[g.clu.values]; g['core']=f[g.clu.values]>=.95; g['case']=c; g['var']=g.alleles>1; CO.append(g)
    ln=np.bincount(R[m,5],weights=R[m,3]-R[m,2],minlength=d['nclu'])/n; ENR.append(pd.DataFrame({'case':c,'cls':cl,'core':f>=.95,'bp':ln}))
    s=L_[(L_.switch.notna())].copy(); s['case']=c; SW.append(s)
print('false positives at 5%',np.array(fp).mean(0).round(3)); ex=pd.DataFrame(ex,columns='case b se bg seg near all'.split()); print('TA effect without arrays beside TA genes',np.round(rem(ex.b.values,ex.se.values),4),ex.near.sum()/ex['all'].sum()); print('size',np.round(rem(ex.bg.values,ex.seg.values),4))
CO=pd.concat(CO); SW=pd.concat(SW); ENR=pd.concat(ENR); print('switch loci tested',len(SW),'>=0.8',(SW.switch>=.8).sum(),'median',SW.switch.median()); print(SW.groupby('case').switch.agg(['size',lambda x:(x>=.8).sum()]).T.to_string())
v=CO[CO['var']&(CO.top<.98)]; e=ENR.groupby('cls').bp.sum(); o=v[v.k%3>0].groupby('cls').size(); o2=v[v.k%3==0].groupby('cls').size(); 
t=pd.DataFrame({'bp':e/e.sum(),'shift':o,'inframe':o2}).fillna(0); t['r_shift']=t['shift']/t['shift'].sum()/t.bp; t['r_in']=t.inframe/t.inframe.sum()/t.bp; print(t.round(3).sort_values('r_shift').to_string())
ac=ENR.groupby(['case','core']).bp.sum().unstack(); vv_=v.groupby(['case','core']).size().unstack().fillna(0); r_=(vv_[False]/ac[False])/(vv_[True]/ac[True]); print('variable repeats per bp, accessory over core'); print(r_.round(2).to_dict())

