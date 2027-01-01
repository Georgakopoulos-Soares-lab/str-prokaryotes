# Origin, terminus and position of repeats (Supplementary Figs. 22 to 24)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.

# ---- Start fetching genome sequences for the origin–terminus analysis, one genus at a time

print(S.head(24).round(2).to_string())
open(N+'/src/window.py','w').write('''# streams one genome per species and keeps dinucleotide counts per 5 kb window of every replicon of at least 200 kb
import sys,os,time,json,threading,urllib.request,concurrent.futures as cf,numpy as np
from isal import igzip
OUT=sys.argv[1]; L=json.load(open(OUT+'/list.json')); RATE=float(sys.argv[2]); W=5000
L=[(a,u) for a,u in L if not os.path.exists(f'{OUT}/{a}.npz')]; t0=time.time(); lock=threading.Lock(); nxt=[t0]; st=[0,0]
LUT=np.full(256,4,np.uint8)
for i,(a,b) in enumerate(zip(b'ACGT',b'acgt')): LUT[a]=i; LUT[b]=i
def work(b):
    r={}
    for q in b.split(b'>')[1:]:
        j=q.find(b'\\n'); s=LUT[np.frombuffer(q[j+1:].replace(b'\\n',b''),np.uint8)]; n=len(s)
        if n<200000: continue
        w=np.arange(n-1)//W; c=s[:-1].astype(np.int64)*5+s[1:]; k=(n-2)//W+1
        r[q[:j].split()[0].decode()]=np.bincount(w*25+c,minlength=k*25).reshape(k,25).astype(np.int16)
        r['len_'+q[:j].split()[0].decode()]=n
    return r
def go(x):
    a,u=x
    for k in range(5):
        with lock: nxt[0]=max(nxt[0]+1/RATE,time.time()); w=nxt[0]-time.time()
        if w>0: time.sleep(w)
        try:
            with urllib.request.urlopen(u,timeout=60) as r: b=r.read()
            np.savez_compressed(f'{OUT}/{a}.tmp.npz',**work(igzip.decompress(b))); os.replace(f'{OUT}/{a}.tmp.npz',f'{OUT}/{a}.npz'); break
        except Exception as e:
            if getattr(e,'code',0)==404: print(a,404,flush=True); break
            time.sleep(2*(k+1))
    else: st[1]+=1; return
    st[0]+=1
    if st[0]%500==0: print(st,len(L),round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(6) as ex: list(ex.map(go,L))
print('DONE',st,flush=True)
''')
os.makedirs(N+'/win',exist_ok=True); rng=np.random.default_rng(1)
P1=Q[Q.domain.astype(str).str.contains('Bacteria')].copy(); P1['r']=rng.random(len(P1)); P1=P1.sort_values('r'); P1['g1']=P1.groupby('genus').cumcount(); P1=P1.sort_values(['g1','r'],kind='stable')
b_=lambda p:(p.replace('ftp://','https://').rstrip('/'),p.rstrip('/').split('/')[-1])
json.dump([(a,'%s/%s_genomic.fna.gz'%b_(p)) for a,p in zip(P1.index,P1.ftp_path)],open(N+'/win/list.json','w')); print(len(P1),P1.genus.nunique(),P1.ftp_path.iloc[0],P1.index[0])
subprocess.Popen(f'setsid nohup {sys.executable} {N}/src/window.py {N}/win 6 > {N}/win.log 2>&1 &',shell=True); time.sleep(25); print(open(N+'/win.log').read(),len(os.listdir(N+'/win')))


# ---- Define the origin and terminus of each chromosome from GC skew and place repeats along it

open(N+'/src/oriter.py','w').write('''# origin and terminus from cumulative GC skew in 5 kb windows; repeats, genes and expected counts by relative position between them
import numpy as np
W=5000; NB=10; RCI=np.array([3,2,1,0])
def skew(M,L):
    B=M.reshape(-1,5,5)[:,:4].sum(2).astype(float); s=B[:,2]-B[:,1]; D=np.cumsum(s-s.mean()); o=int(D.argmin()); t=int(D.argmax()); n=len(s)
    ori=min((o+1)*W,L)%L; ter=min((t+1)*W,L)%L; r=((ter-ori)%L)/L; i=np.arange(n); x=np.minimum(i*W+W/2,L-1); rt=((x-ori)%L)<((ter-ori)%L); gc=B[:,1]+B[:,2]
    lead=(s[rt].sum()-s[~rt].sum())/max(gc.sum(),1); e=s/np.maximum(gc,1); se=e.std()/np.sqrt(n) if n>3 else 1; return ori,ter,r,lead,(e[rt].mean()-e[~rt].mean())/(2*se) if rt.any() and (~rt).any() else 0
def coord(x,ori,ter,L):  # relative distance from origin (0) to terminus (1) and whether the forward strand is the leading strand
    x=np.asarray(x,float); a=(x-ori)%L; R=(ter-ori)%L; rt=a<R; return np.where(rt,a/max(R,1),((ori-x)%L)/max(L-R,1)),rt
def table(M,L,ori,ter):  # dinucleotide counts per position bin, read on the leading strand
    x=np.minimum(np.arange(len(M))*W+W/2,L-1); d,rt=coord(x,ori,ter,L); b=np.minimum((d*NB).astype(int),NB-1); T=M.reshape(-1,5,5)[:,:4,:4].astype(float); T=np.where(rt[:,None,None],T,T.transpose(0,2,1)[:,::-1,::-1]); out=np.zeros((NB,4,4)); np.add.at(out,b,T); return out
''')
import oriter; importlib.reload(oriter); import agglib as AG
def expct(T):  # expected counts of each repeat class in each bin
    n=T.sum((1,2)); a9,_=AG.expect(T,1,9,True); _,g8=AG.expect(T,1,8,True); e=[a9,g8,AG.expect(T,2,10)+AG.expect(T,4,12),AG.expect(T,3,12),sum(AG.expect(T,k,3*k) for k in(5,7,8)),sum(AG.expect(T,k,3*k) for k in(6,9))]; return np.stack(e,1)*n[:,None]
hs=np.searchsorted(HT[:,0],np.arange(nG+1)); gs_=np.searchsorted(GT[:,0],np.arange(nG+1)); assert (np.diff(HT[:,0])>=0).all() and (np.diff(GT[:,0])>=0).all()
pidx={a:i for i,a in enumerate(panel)}; ESS=np.array([('ribosomal protein' in p) for p in plist]+[False])
def one(a):
    gi=pidx[a]; z=np.load(f'{N}/win/{a}.npz'); reg=pickle.load(open(f'{N}/gp/{a}.pk','rb'))[0]
    c=[(r[1],ri,r[0]) for ri,r in enumerate(reg) if r[3]=='chromosome' and r[2] and r[0] in z.files]
    if not c: return None
    L,ri,sid=max(c); L=int(z['len_'+sid]); M=z[sid]; ori,ter,r,lead,zz=oriter.skew(M,L); T=oriter.table(M,L,ori,ter); E=expct(T); dn=dna.get((a,sid)); dd=min((dn-ori)%L,(ori-dn)%L)/L if dn is not None else np.nan
    H=HT[hs[gi]:hs[gi+1]]; H=H[H[:,1]==ri]; d,rt=oriter.coord(H[:,2]+H[:,3]/2,ori,ter,L); b=np.minimum((d*10).astype(int),9); o=np.zeros((10,6,2)); w=H[:,7]==1; np.add.at(o,(b,H[:,6],w.astype(int)),1)
    ar=(H[:,4]>=5)&(H[:,5]>=4); oa=np.zeros((10,2)); np.add.at(oa,(b[ar],w[ar].astype(int)),1)
    gc1=H[:,6]==1; onlead=np.where(rt[gc1],H[gc1,18]==2,H[gc1,18]==1); og=np.zeros((10,2)); np.add.at(og,(b[gc1],onlead.astype(int)),1)
    g=GT[gs_[gi]:gs_[gi+1]]; g=g[g[:,1]==ri]; dg,rg=oriter.coord((g[:,2]+g[:,3])/2,ori,ter,L); bg=np.minimum((dg*10).astype(int),9); cod=np.zeros((10,nC)); np.add.at(cod,(bg,pc[g[:,5]]),g[:,3]-g[:,2]); co=(g[:,4]==1)==rg; cs=np.zeros((10,2)); np.add.at(cs,(bg,co.astype(int)),g[:,3]-g[:,2])
    fs=w&np.isin(H[:,6],(0,1,2,4)); hc=((H[:,11]==1)==rt); of=np.zeros((10,2)); np.add.at(of,(b[fs],hc[fs].astype(int)),1); rb=np.zeros(10); np.add.at(rb,bg[ESS[g[:,5]]],1)
    return dict(gi=gi,L=L,ori=ori,ter=ter,arm=r,lead=lead,z=zz,dna=dd,bp=T.sum((1,2)),E=E,o=o,oa=oa,og=og,cod=cod,cs=cs,of=of,rb=rb,gc=(T[:,1:3].sum((1,2))/T.sum((1,2))),Cg=T.sum(2)[:,1:3])
print(len(os.listdir(N+'/win')),len(os.listdir(N+'/case')))
wa=[f[:-4] for f in os.listdir(N+'/win') if f.endswith('.npz') and '.tmp' not in f and f[:-4] in pidx]; OR=[x for x in map(one,wa) if x]; X_=pd.DataFrame([{k:v for k,v in x.items() if np.isscalar(v)} for x in OR]); print(len(OR)); print(X_[['arm','lead','z','dna']].describe().round(3).to_string())
for a in ('GCF_000005845.2','GCF_000009045.1'): 
    if a in pidx and os.path.exists(f'{N}/win/{a}.npz'): x=one(a); print(a,x['ori'],x['ter'],x['dna'])


# ---- Trial of the origin-to-terminus analysis on the genomes fetched so far

LBL=RC+['array, 5–9 bp unit']
def stackOR(OR):
    S_={k:np.stack([x[k] for x in OR]) for k in ('bp','E','o','oa','og','cod','cs','of','rb','gc','Cg')}; X=pd.DataFrame([{k:v for k,v in x.items() if np.isscalar(v)} for x in OR]); X['asm']=[panel[g] for g in X.gi]; X['order']=Q.order.reindex(X.asm).astype(str).values; X['ok']=(X.arm.between(.35,.65))&(X.z>=5); X['near']=X.dna<=.05
    for c in ('ldt','ldp','dt_h','dt_pred','phylum','genus','bp'): X[c+'_']=Q[c].reindex(X.asm).values
    return X,S_
def curve(O,E,ordv,nb=500,cap=20,seed=5):  # observed over expected per position bin; each genome's expectation sums to its own total
    tot=O.sum(1); E=E*(tot/np.maximum(E.sum(1),1e-12))[:,None]; w=np.minimum(1,cap/np.maximum(tot,1))[:,None]; f,_=pd.factorize(ordv); k=f.max()+1; A=np.zeros((k,O.shape[1]));B=np.zeros((k,O.shape[1])); np.add.at(A,f,O*w); np.add.at(B,f,E*w); W_=np.random.default_rng(seed).multinomial(k,np.ones(k)/k,size=nb); R=(W_@A)/np.maximum(W_@B,1e-9); r=A.sum(0)/B.sum(0); late=lambda a,b:(a[...,7:].sum(-1)/b[...,7:].sum(-1))/(a[...,:3].sum(-1)/b[...,:3].sum(-1)); l0=late(A.sum(0),B.sum(0)); lb=late(W_@A,W_@B); return r,*np.percentile(R,[2.5,97.5],axis=0),l0,*np.percentile(lb,[2.5,97.5]),int(tot.sum())
def summary(X,S_,m):
    X=X[m]; g=lambda k:S_[k][m.values]; ig=np.maximum(g('bp')-g('cod').sum(2),0); cod=g('cod').sum(2); rows=[]
    ov=X.order.values
    for i,l in enumerate(LBL):
        o=g('o')[:,:,i] if i<6 else g('oa'); E=g('E')[:,:,i] if i<6 else None
        rows.append((l,'per Mb',*curve(o.sum(2),g('bp'),ov)[3:])); 
        if E is not None: rows.append((l,'vs composition',*curve(o.sum(2),E,ov)[3:]))
        rows.append((l,'intergenic, per intergenic Mb',*curve(o[:,:,0],ig,ov)[3:])); rows.append((l,'in genes, per coding Mb',*curve(o[:,:,1],cod,ov)[3:]))
    rows.append(('ribosomal protein genes','per Mb',*curve(g('rb'),g('bp'),ov)[3:])); 
    for c in ('Transposase, integrase','Phage','Translation','Hypothetical or uncharacterized'): rows.append((c,'bp per Mb',*curve(g('cod')[:,:,ci[c]]/1000,g('bp'),ov)[3:]))
    rows.append(('intergenic sequence','per Mb',*curve(ig/1000,g('bp'),ov)[3:]))
    return pd.DataFrame(rows,columns='what how late_early lo hi n'.split())
X_,S_=stackOR(OR); print(X_.ok.mean(),X_.near.mean()); print(summary(X_,S_,X_.ok).round(2).to_string())


# ---- Relate within-species repeat variation to position between origin and terminus, and test switching against shuffled frames

V0,VI=pickle.load(open(N+'/var.pkl','rb')); spn=dict(enumerate(VI.spid)); acc_of=dict(zip(Q.spid,Q.index)); V0['asm']=V0.sp.map(spn).map(acc_of); print(V0.asm.notna().mean(), V0.asm.nunique())
def variation():
    rows=[]
    for a,v in V0[V0.asm.notna()].groupby('asm'):
        fn=f'{N}/win/{a}.npz'
        if not os.path.exists(fn): continue
        x=one(a)
        if x is None or not (.35<=x['arm']<=.65) or x['z']<5: continue
        q=Rp[(Rp.asm==a)]; z=np.load(fn); sid=[s for s in z.files if s.startswith('len_') and int(z[s])==x['L']][0][4:]; r=q[q.acc==sid]
        if not len(r): continue
        rows.append((a,r.vol.iloc[0],int(r.i.iloc[0]),x['ori'],x['ter'],x['L'],v))
    out=[]
    for vol,g in pd.DataFrame(rows,columns='a vol i ori ter L v'.split()).groupby('vol'):
        z=np.load(f'{N}/bulk/{vol}.npz'); hr=z['h_rec']; o=np.argsort(hr,kind='stable'); rs=hr[o]; H={c:z['h_'+c] for c in('start','k','up','dn')}
        for t in g.itertuples():
            q=o[np.searchsorted(rs,t.i):np.searchsorted(rs,t.i,'right')]; h=pd.DataFrame({'k':H['k'][q],'up':H['up'][q],'dn':H['dn'][q],'st':H['start'][q]}); m=t.v.merge(h,on=['k','up','dn'],how='inner'); m['d']=oriter.coord(m.st.values,t.ori,t.ter,t.L)[0]; m['a']=t.a; out.append(m[['a','k','unit','major','mn','mx','n','d']])
    return pd.concat(out,ignore_index=True)
vp=variation(); vp['order']=Q.order.reindex(vp.a).astype(str).values; vp['var']=vp.mx>vp.mn; vp['c']=np.where(vp.k==1,np.where(np.isin(vp.unit&3,(1,2)),1,0),np.where(vp.k<=4,2,3)); print(len(vp),vp.a.nunique(),vp['var'].mean())
def varpos(vp):
    p=vp.groupby(['c','k','major'])['var'].transform('mean'); sp=vp.groupby('a')['var'].transform('sum')/p.groupby(vp.a).transform('sum'); vp=vp.assign(e=p*sp,b=np.minimum((vp.d*10).astype(int),9)); res=[]
    for l,m in [('all',vp.k>0)]+[(l,vp.c==i) for i,l in enumerate(('A/T tracts','G/C tracts','2–4 bp units','5–9 bp units'))]:
        q=vp[m]; ids,u=pd.factorize(q.a); O=np.zeros((len(u),10)); E=np.zeros((len(u),10)); np.add.at(O,(ids,q.b.values),q['var'].values); np.add.at(E,(ids,q.b.values),q.e.values); g=O.sum(1)>0; ov=Q.order.reindex(u).astype(str).values; c_=curve(O[g],E[g],ov[g]); res.append((l,*c_[3:],c_[0].round(2)))
    return res
for r in varpos(vp): print(r[0],np.round(r[1:4],3),r[4],r[5])
# shuffled frames
rng=np.random.default_rng(4); ob=[];nu=[]
for c in CASES:
    k_=c.replace(' ','_'); a=pickle.load(open(f"{N}/case/an_{k_}.pk",'rb')); L_=a['L']; U_=a['U']; t=set(L_[L_.switch.notna()].key); U_=U_[U_.key.isin(t)]
    for key,q in U_.groupby('key'):
        fr=q.ln.values%3; on=(q.ins&(q.ps==0)).values; 
        def sw(f): 
            s=[on[f==x].mean() for x in (0,1,2) if (f==x).sum()>=3]; return max(s)-min(s) if len(s)>1 else 0
        ob.append(sw(fr)); nu.append(np.mean([sw(rng.permutation(fr))>=.8 for _ in range(50)]))
print('switch >=0.8 observed',np.mean(np.array(ob)>=.8),'shuffled',np.mean(nu),len(ob)); print(len(os.listdir(N+'/win')))


# ---- Origin-to-terminus analysis on all genomes fetched so far, with growth rate

def position_all():
    global OR,X_,S_
    have={panel[x['gi']] for x in OR}; wa=[f[:-4] for f in os.listdir(N+'/win') if f.endswith('.npz') and '.tmp' not in f and f[:-4] in pidx and f[:-4] not in have]; OR+=[x for x in map(one,wa) if x]; X_,S_=stackOR(OR); return len(OR)
print(position_all(),X_.ok.sum(),X_[X_.ok].genus_.nunique(),X_[X_.ok].dna.median()); PS=summary(X_,S_,X_.ok); print(PS.round(3).to_string()); 
near=X_.ok&X_.near; print('dnaA near',near.sum()); p2=summary(X_,S_,near); print(p2[p2.how.isin(['vs composition','per Mb'])][['what','how','late_early','lo','hi']].round(2).to_string())
for l,c,m_ in (('measured','ldt_',1),('predicted','ldp_',1)):
    v=X_[c]; ok=X_.ok&v.notna(); q=np.nanquantile(v[ok],[1/3,2/3]); 
    for t_,m in (('fast',v<=q[0]),('mid',(v>q[0])&(v<=q[1])),('slow',v>q[1])): s=summary(X_,S_,ok&m); print(l,t_,(ok&m).sum(),{k:f"{a:.2f} ({b:.2f}-{d:.2f})" for k,h,a,b,d in s[['what','how','late_early','lo','hi']].values if (h=='vs composition' and k in ('A/T tract','G/C tract','5, 7 or 8 bp unit')) or (k.startswith('array') and h=='per Mb') or k.startswith('ribos')})

