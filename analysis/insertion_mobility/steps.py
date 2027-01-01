# Steps of the analysis of insertions, their hosts and their proteins, in the order they were run. See README.md.
# Steps that failed, listed files or only drew figures are left out, so the numbers have gaps. The work folder is $STR_WORK/mobility.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- step 5
try:
    import sys,lzma,shutil,re,numpy as np,pandas as pd,os,collections
    H=STR_WORK+'/mobility'; S=H+'/z/STR_prokaryotes_data/7_Intermediate_files'; N=H+'/work/.cache/ncbi'
    if not os.path.exists(N+'/panelgenes_compact.npz'):
        with lzma.open(S+'/panelgenes_compact.npz.xz') as a,open(N+'/panelgenes_compact.npz','wb') as b: shutil.copyfileobj(a,b,1<<24)
    unpack=lambda a:np.ascontiguousarray(a.T).reshape(-1).view(np.int32)
    z=np.load(N+'/panelgenes_compact.npz')
    n=z['G0'].shape[1]; G=np.empty((n,7),np.int32)
    for j in (1,4,5,6): G[:,j]=unpack(z[f'G{j}'])
    G[:,0]=np.cumsum(unpack(z['G0']),dtype=np.int64); L=unpack(z['G3']).astype(np.int64)*3+z['Gr'].astype(np.int64); e=np.cumsum(unpack(z['G2']).astype(np.int64)+L); G[:,3]=e; G[:,2]=e-L
    pl=z['pl']; panel=z['panel']; IG=z['IG']; print(G.shape,len(pl),panel[:2],IG.shape); print(G[:4])
    np.savez(N+'/genes.npz',G=G,pl=pl,panel=panel)
    c=np.bincount(G[:,5],minlength=len(pl)); gen=lambda p:len(np.unique(G[G[:,5]==p,0]))
except Exception:
    __import__("builtins").print("cell 5 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 7
import pickle
FH=N+'/fhb'
F=pd.read_pickle(FH+'/F.pkl'); print(F.shape,F.columns.tolist()); 
b=pd.read_pickle(FH+'/bound.pkl'); print(type(b)); print(b.head(3).to_string()[:1500] if hasattr(b,'head') else str(b)[:1500])
import subprocess; print(subprocess.run("grep -n 'bound.pkl' -B70 "+STR_WORK+"/str-prokaryotes/analysis/22*.py | cut -c1-900 | tail -90",shell=True,capture_output=True,text=True).stdout)

# ---- step 8
z=G[:,5]; print(z.min(),(z<0).sum(), z.max()); 
c=np.bincount(np.maximum(z,0),minlength=len(pl)); 
o=np.argsort(z,kind='stable'); zs=z[o]
def gen(p): a,b=np.searchsorted(zs,[p,p+1]); return len(np.unique(G[o[a:b],0]))
np.savez(N+'/genes.npz',G=G,pl=pl,panel=panel)
for pat in ['four helix bundle','GxxExxY','endonuclease domain-containing protein','DUF559','Avd|diversity-generating','transposase','S20|bL20|uS13|bL19|uL18','bAvd|Vsr|Uma2']:
    ix=[i for i,p in enumerate(pl) if re.search(pat,str(p))]; ix.sort(key=lambda i:-c[i]); print(pat,[(str(pl[i]),int(c[i]),gen(i)) for i in ix[:16 if 'transp' in pat else 6]])
P=pd.read_csv(S+'/csv/panel_finished_genomes.csv.gz',usecols=['assembly_accession','ftp_path','tip','phylum','class','order','family','genus','organism_name','genome_size'],low_memory=False).set_index('assembly_accession')
print(P.shape, P.index.isin(panel).mean())
nm={str(p):i for i,p in enumerate(pl)}
FAM={'TIGR02436':'four helix bundle protein','GxxExxY':'GxxExxY protein','DUF559':'endonuclease domain-containing protein'}
gs={k:set(np.unique(G[z==nm[v],0])) for k,v in FAM.items()}
print({k:len(v) for k,v in gs.items()},'union',len(set.union(*gs.values())),'T&G',len(gs['TIGR02436']&gs['GxxExxY']))
print(P.genome_size.loc[panel[sorted(set.union(*gs.values()))]].sum()/1e9)

# ---- step 9
d2=set(np.unique(G[z==nm['DUF559 domain-containing protein'],0]))
U_=sorted(set.union(*gs.values())|d2); pr=sorted(gs['TIGR02436'])+[g for g in sorted(gs['GxxExxY']) if g not in gs['TIGR02436']]; pr+= [g for g in U_ if g not in set(pr)]
os.makedirs(STR_WORK+'/mobility/fna',exist_ok=True)
with open(STR_WORK+'/mobility/dl.txt','w') as f:
    for g in pr:
        fp=P.ftp_path[panel[g]].replace('ftp://','https://').rstrip('/'); f.write(f"{panel[g]} {fp}/{fp.rsplit('/',1)[1]}_genomic.fna.gz\n")
print(len(pr))
tsv=pd.read_csv(STR_WORK+'/mobility/hmm/hmm_PGAP.tsv',sep='\t',low_memory=False)
print(tsv[tsv.product_name.isin(['endonuclease domain-containing protein','DUF559 domain-containing protein','four helix bundle protein','GxxExxY protein'])].iloc[:,[0,1,2,3,5,6,8,10,19]].to_string())

# ---- step 12
import gzip
from scipy import sparse,stats
sp=pd.read_csv(S+'/gene_screen/species.csv.gz',low_memory=False); fm=pd.read_csv(S+'/gene_screen/families.csv.gz'); X=sparse.load_npz(S+'/gene_screen/presence.npz').tocsr().astype(bool)
print(X.shape,sp.tip.duplicated().sum(),fm.gene_class.value_counts().to_dict())
for v in list(FAM.values())+['DUF559 domain-containing protein']: print(v, fm[fm.family==v].values.tolist())
def parse(s):
    par=[-1];bl=[0.];nm_=[None];node=0
    for m in re.finditer(r"\(|\)|,|;|'(?:[^']|'')*'|:[^,();]+|[^,();:']+",s):
        t=m.group()
        if t=='(': par.append(node);bl.append(0.);nm_.append(None);node=len(par)-1
        elif t==',': par.append(par[node]);bl.append(0.);nm_.append(None);node=len(par)-1
        elif t==')': node=par[node]
        elif t==';': break
        elif t[0]==':': bl[node]=float(t[1:])
        else: nm_[node]=t.strip("'")
    return np.array(par),np.array(bl),nm_
tb=parse(gzip.open(S+'/gene_screen/bac.tree.gz','rt').read())
def prune(tb,tips):
    par,bl,nm_=tb; ix={n:i for i,n in enumerate(nm_) if n and n[:3] in('RS_','GB_')}; keep=np.array([ix[t] for t in tips]); n=len(par); cnt=np.zeros(n,int); mark=np.zeros(n,bool); mark[keep]=1
    for i in range(n-1,0,-1):
        if mark[i]: mark[par[i]]=1; cnt[par[i]]+=1
    # children lists collapsed to nodes with >1 kept child or tips
    dep=np.zeros(n)
    for i in range(1,n): dep[i]=dep[par[i]]+bl[i]
    tipn=np.zeros(n,bool); tipn[keep]=1; use=mark&(tipn|(cnt>1)); up=np.full(n,-1)
    for i in range(1,n): p=par[i]; up[i]=p if use[p] else up[p]
    nodes=np.flatnonzero(use); pos={int(v):k for k,v in enumerate(nodes)}
    return dict(par=np.array([pos.get(int(up[i]),-1) for i in nodes]),dep=dep[nodes],tip={int(pos[int(k)]):j for j,k in enumerate(keep)},ntip=len(keep))
bacm=sp.domain.eq('Bacteria')&sp.tip.isin(set(n for n in tb[2] if n)); bi=np.flatnonzero(bacm); print('bacterial species in tree',len(bi))
T=prune(tb,sp.tip.values[bi]); 
Xb=X[bi]; cnt=np.asarray(Xb.sum(0)).ravel(); use=np.flatnonzero(cnt>=200); Xd=Xb[:,use].toarray(); print(len(use))
def fitch(T,D):
    m=len(T['par']); n=D.shape[1]; s0=[None]*m; s1=[None]*m; ch=np.zeros(n,int)
    for i in range(m-1,-1,-1):
        if i in T['tip']: v=D[T['tip'][i]]; a,b=~v,v
        else: a,b=s0[i],s1[i]
        s0[i]=s1[i]=None
        p=T['par'][i]
        if p<0: break
        if s0[p] is None: s0[p],s1[p]=a.copy(),b.copy()
        else:
            ia,ib=s0[p]&a,s1[p]&b; e=~(ia|ib); ch+=e; s0[p]=np.where(e,s0[p]|a,ia); s1[p]=np.where(e,s1[p]|b,ib)
    return ch
ch=fitch(T,Xd); g_=np.minimum(cnt[use],len(bi)-cnt[use]); RI=(g_-ch)/(g_-1)
R=pd.DataFrame(dict(family=fm.family.values[use],cls=fm.gene_class.values[use],n=cnt[use],changes=ch,RI=RI)); R['per']=R.changes/g_
R.to_csv(STR_WORK+'/mobility/patchiness_all.csv',index=False)
for v in list(FAM.values())+['DUF559 domain-containing protein']: 
    r=R[R.family==v].iloc[0]; q=R[(R.n>r.n/1.25)&(R.n<r.n*1.25)&(R.family!=v)]; print(v,r.n,r.changes,round(r.per,3),'pctile among prevalence-matched',round((q.per<r.per).mean(),3),len(q)); print(q.groupby('cls').per.agg(['size','median']).round(3).T.to_string())

# ---- step 13
def sh(c): r=subprocess.run(c,shell=True,capture_output=True,text=True); return (r.stdout+r.stderr)
print(sh("grep -n 'three_insertion\\|joint' -B25 -A6 "+STR_WORK+"/str-prokaryotes/analysis/37*.py | cut -c1-1200 | head -90"))
print(sh("sed -n 80,140p "+STR_WORK+"/str-prokaryotes/src/strlib.py | cut -c1-900; cat "+STR_WORK+"/str-prokaryotes/Makefile; ls "+STR_WORK+"/mobility/fna | wc -l; du -sh "+STR_WORK+"/mobility/fna; ls "+STR_WORK+"/mobility/hmm"))

# ---- step 17
for t in ('bac','ar'):
    open(f'{N}/{t}.tree','w').write(gzip.open(f'{S}/gene_screen/{t}.tree.gz','rt').read())
os.makedirs(N+'/src',exist_ok=True); print(sh(f'cp {STR_WORK}/str-prokaryotes/src/*.py {STR_WORK}/str-prokaryotes/src/*.c {N}/src/; cd {N}/src; gcc -O3 -march=native -shared -fPIC -o pic2.so pic.c -lm; gcc -O3 -march=native -shared -fPIC -o ir.so hairpin.c; ls {N}/src | wc -l'))
sys.path.insert(0,N+'/src'); import strlib as SL
sp['y_arr_c']=np.log2(sp.arrays_corrected+.5)
D=sp[['accession','tip','bp','gcf','draft','n_families','y_arrays','y_gc_tracts','y_at_tracts','y_units_2_4bp','y_all_STRs','order','class','phylum','family','genus']].copy(); D=D[D.tip.isin(SL.tipi)].reset_index(drop=True)
SL.ordlab=D.drop_duplicates('tip').set_index('tip')[['order','class','phylum']]
pos=pd.Series(np.arange(len(sp)),index=sp.accession); fi={f:i for i,f in enumerate(fm.family)}
def pres(name): return np.asarray(X[pos[D.accession].values][:,fi[name]].todense()).ravel().astype(float)
D['fh']=pres(FAM['TIGR02436']);D['gx']=pres(FAM['GxxExxY']);D['du']=pres(FAM['DUF559']);D['du2']=pres('DUF559 domain-containing protein'); D['duany']=np.maximum(D.du,D.du2)
tn=fm.family[fm.family.str.contains('transposase')].tolist(); M=X[pos[D.accession].values][:,[fi[t] for t in tn]]; D['ntn']=np.log2(np.asarray(M.sum(1)).ravel()+1.); D['lnf']=np.log2(D.n_families)
print(len(D),D[['fh','gx','du','du2','duany']].sum().to_dict())
import time; t0=time.time(); out=[]
def run(y,tr,cov,lab):
    r=SL.fit(D,y,tr=tr,cov=cov)
    for i,f in enumerate(tr): out.append((lab,y,'+'.join(tr),f,2**r['b'][i],2**(r['b'][i]-1.96*r['SE'][i]),2**(r['b'][i]+1.96*r['SE'][i]),r['P'][i],r['lam'],r['n']))
base=('ls','gz','gz2','draft')
for f in ('fh','gx','du','duany'): run('y_arrays',[f],base,'alone')
run('y_arrays',['fh','gx','du'],base,'joint'); run('y_arrays',['fh','gx','duany'],base,'joint'); print(round(time.time()-t0))
J=pd.DataFrame(out,columns='model y terms term fold lo hi p lam n'.split()); print(J.round(4).to_string()); print(sh('ls '+STR_WORK+'/mobility/fna | wc -l'))

# ---- step 18
for y in ('y_gc_tracts','y_at_tracts','y_units_2_4bp','y_all_STRs'): run(y,['fh','gx','duany'],base,'joint')
run('y_arrays',['fh','gx','duany'],base+('lnf',),'joint, gene content'); run('y_arrays',['fh','gx','duany'],base+('lnf','ntn'),'joint, gene content and transposases')
D['fhgx']=D.fh*D.gx; D['fhdu']=D.fh*D.duany; D['gxdu']=D.gx*D.duany
run('y_arrays',['fh','gx','duany','fhgx','fhdu','gxdu'],base,'joint with interactions')
full=D
for lab,m in (('joint, complete genomes',D.draft==0),('joint, draft genomes',D.draft==1),('joint, Bacteroidota only',D.phylum=='Bacteroidota'),('joint, without Bacteroidota',D.phylum!='Bacteroidota')):
    D=full[m].reset_index(drop=True); run('y_arrays',['fh','gx','duany'],base if 'geno' not in lab else ('ls','gz','gz2'),lab)
D=full
J=pd.DataFrame(out,columns='model y terms term fold lo hi p lam n'.split()); J.to_csv(STR_WORK+'/mobility/joint.csv',index=False); print(J.iloc[10:].drop(columns='terms').round(4).to_string())
ct=pd.crosstab([D.fh,D.gx],D.duany); print(ct); 
print('genera-level phi',D.groupby('genus')[['fh','gx','duany']].mean().corr(method='spearman').round(2).to_string())
print('species with both fh&gx',(D.fh*D.gx).sum(),'by phylum',D[(D.fh*D.gx)>0].phylum.value_counts().head(5).to_dict()); print(sh('ls '+STR_WORK+'/mobility/fna | wc -l'))

# ---- step 24
B_='TCAG'; CT={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate(B_) for j,b in enumerate(B_) for k,c in enumerate(B_)}
tr_=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(tr_)[::-1]; aa=lambda s:''.join(CT.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
def fna(a):
    S_=[]
    for r in gzip.open(f'{STR_WORK}/mobility/fna/{a}.fna.gz','rt').read().split('>')[1:]: h,q=r.split('\n',1); S_.append((h.split()[0],re.sub('[^ACGT]','N',q.replace('\n','').upper())))
    return S_
gi={str(p):i for i,p in enumerate(panel)}; g0=np.searchsorted(G[:,0],np.arange(len(panel)+1))
def test(a):
    s=fna(a); q=G[g0[gi[a]]:g0[gi[a]+1]]; res=collections.Counter()
    for r in q[:300]:
        for off in (0,1):
            if r[1]>=len(s): res['noctg']+=1; continue
            x=s[r[1]][1][r[2]-off:r[3]]; x=x if r[4]==1 else rc(x)
            if len(x)%3==0 and len(x): p=aa(x); res[(off,'ok' if p[-1]=='*' and '*' not in p[:-1] else 'bad')]+=1
    return res
print(np.unique(G[:200000,4]),np.unique(G[:,6]))
av=[f[:-7] for f in os.listdir(STR_WORK+'/mobility/fna') if f.endswith('.gz')]; print(len(av))
for a in av[:4]: print(a,test(a))
# replicon check on multi-replicon genomes
multi=[a for a in av[:200] if G[g0[gi[a]]:g0[gi[a]+1],1].max()>0][:6]
def test2(a):
    s=fna(a); q=G[g0[gi[a]]:g0[gi[a]+1]]; o={}
    for r_ in np.unique(q[:,1]):
        z_=q[q[:,1]==r_][:60]; ok=0;n_=0
        for r in z_:
            x=s[r_][1][r[2]-0:r[3]] if r_<len(s) else ''; x=x if r[4]==1 else rc(x)
            if len(x)%3==0 and len(x): n_+=1; p=aa(x); ok+=p[-1]=='*' and '*' not in p[:-1]
        o[int(r_)]=(n_,ok)
    return o,len(s)
for a in multi: print(a,test2(a))

# ---- step 28
C=pd.read_pickle(FH+'/C.pkl'); print(len(C)); h=F[F.irs>=30].copy(); 
h['d5']=h.lu-h.u1; h['d3']=h.v0; h['out5']=h.gu-(h.lu-h.u0); h['out3']=h.gd-h.v1; h['idn']=h.pairs/h.L; h['alen']=((h.u1-h.u0)+(h.v1-h.v0))/2; h['elen']=(h.lu-h.u0)+(h.b-h.a)+h.v1
arm5=[s[a-lu+u0:a-lu+u1] for s,a,lu,u0,u1 in zip(h.s,h.a,h.lu,h.u0,h.u1)]; arm3=[s[b+v0:b+v1] for s,b,v0,v1 in zip(h.s,h.b,h.v0,h.v1)]; h['arm5']=arm5; h['arm3']=arm3
gc=lambda s:(s.count('G')+s.count('C'))/max(len(s),1)
h['gca']=[gc(a+b) for a,b in zip(arm5,arm3)]; h['gcg']=[gc(s[a:b]) for s,a,b in zip(h.s,h.a,h.b)]; h['gcf']=[gc(s[:200]+s[-200:]) for s in h.s]
q=lambda x:np.round(np.nanquantile(x,[.1,.25,.5,.75,.9]),2).tolist()
print('n',len(h),h.gen.nunique(),h.ph.nunique()); 
for c_ in ['pairs','alen','idn','d5','d3','out5','out3','elen','gca','gcg','gcf']: print(c_,q(h[c_]))
hc=C[C.irs>=30]; print('controls w/ hp',len(hc),'pairs',q(hc.pairs),'d5',q(hc.lu-hc.u1),'d3',q(hc.v0))
print('strong hairpins >=20 pairs with idn>=.8',((h.pairs>=20)&(h.idn>=.8)).sum())
# by phylum
print(h.groupby('ph').agg(n=('pairs','size'),gen=('gen','nunique'),pairs=('pairs','median'),d5=('d5','median'),d3=('d3','median'),elen=('elen','median')).sort_values('n',ascending=False).head(10))
# neighbouring overlap with adjacent genes: hairpin only within gap?
print('arms reach into neighbour genes',((h.out5<0)|(h.out3<0)).mean())
import subprocess as sbp; print(sh('ls '+STR_WORK+'/mobility/fna|wc -l; ls -la '+STR_WORK+'/mobility/af/params | head'))

# ---- step 29
WANT={'four helix bundle protein':'TIGR02436','GxxExxY protein':'GxxExxY','endonuclease domain-containing protein':'DUF559a','DUF559 domain-containing protein':'DUF559b',
 '50S ribosomal protein L20':'rpL20','50S ribosomal protein L19':'rpL19','30S ribosomal protein S13':'rpS13','50S ribosomal protein L18':'rpL18','30S ribosomal protein S11':'rpS11','50S ribosomal protein L17':'rpL17',
 'IS200/IS605 family transposase':'IS200','IS630 family transposase':'IS630','IS5 family transposase':'IS5','IS4 family transposase':'IS4','IS3 family transposase':'IS3','IS66 family insertion sequence element accessory protein TnpB':'IS66B','diversity-generating retroelement protein Avd':'Avd'}
print({k:int(c[nm[k]]) if k in nm else None for k in WANT})
pickle.dump(dict(want={nm[k]:v for k,v in WANT.items() if k in nm},pl=pl),open(STR_WORK+'/mobility/want.pkl','wb'))
os.makedirs(STR_WORK+'/mobility/s',exist_ok=True)
open(STR_WORK+'/mobility/s/extract.py','w').write(r'''
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')
import os,sys,re,gzip,pickle,numpy as np
from multiprocessing import Pool
N=STR_WORK+'/mobility/work/.cache/ncbi'; O=STR_WORK+'/mobility/loci'; os.makedirs(O,exist_ok=True); FL=1500
tr_=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(tr_)[::-1]
B='TCAG'; CT={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
aa=lambda s:''.join(CT.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
w=pickle.load(open(STR_WORK+'/mobility/want.pkl','rb')); want,pl=w['want'],w['pl']
z=np.load(N+'/genes.npz',allow_pickle=True); G=z['G']; panel=z['panel']; g0=np.searchsorted(G[:,0],np.arange(len(panel)+1)); gi={str(p):i for i,p in enumerate(panel)}
KEEP={'TIGR02436','GxxExxY','DUF559a','DUF559b','IS200','Avd'}
def one(a):
    f=f'{O}/{a}.pkl'
    if os.path.exists(f): return 1
    S=[]
    for r in gzip.open(f'{STR_WORK}/mobility/fna/{a}.fna.gz','rt').read().split('>')[1:]: h,q=r.split('\n',1); S.append((h.split()[0],re.sub('[^ACGT]','N',q.replace('\n','').upper())))
    q=G[g0[gi[a]]:g0[gi[a]+1]]; n=len(q); out=[]
    for i in np.flatnonzero(np.isin(q[:,5],list(want))):
        _,r,s,e,st,p,ps=q[i]
        if r>=len(S): continue
        ctg=S[r][1]; x=ctg[s:e]; x=x if st==1 else rc(x); fam=want[p]; prot=aa(x)
        d=dict(asm=a,fam=fam,ctg=S[r][0],s=int(s),e=int(e),st=int(st),ps=int(ps),prot=prot,i=int(i))
        if fam in KEEP:
            L=q[i-1] if i>0 and q[i-1][1]==r else None; R=q[i+1] if i+1<n and q[i+1][1]==r else None
            lo=max(0,s-FL); seq=ctg[lo:e+FL]; oa,ob=s-lo,e-lo; gl=s-L[3] if L is not None else -1; gr=R[2]-e if R is not None else -1; sl=L is not None and L[4]==st; sr=R is not None and R[4]==st; pu,pd=(str(pl[L[5]]) if L is not None else ''),(str(pl[R[5]]) if R is not None else '')
            if st==0: seq=rc(seq); oa,ob=len(seq)-ob,len(seq)-oa; gl,gr,sl,sr,pu,pd=gr,gl,sr,sl,pd,pu
            d.update(seq=seq,a=int(oa),b=int(ob),gu=int(gl),gd=int(gr),su=bool(sl),sd=bool(sr),pu=pu,pd=pd)
        out.append(d)
    pickle.dump(out,open(f+'.t','wb')); os.replace(f+'.t',f); return 1
if __name__=='__main__':
    A=[f[:-7] for f in os.listdir(STR_WORK+'/mobility/fna') if f.endswith('.fna.gz')]; A=[a for a in A if not os.path.exists(f'{O}/{a}.pkl')]
    with Pool(3) as p: r=p.map(one,A,chunksize=8)
    print(len(A),sum(r))
''')
t0=time.time(); print(sh(f'{sys.executable} {STR_WORK}/mobility/s/extract.py; ls {STR_WORK}/mobility/fna | wc -l'),time.time()-t0)

# ---- step 30
try:
    os.chdir(STR_WORK+'/mobility/pdb'); BP='https://pdbsnapshots.s3.us-west-2.amazonaws.com/20260101/pub/pdb/'
    print(sh(f'curl -sf -O {BP}derived_data/pdb_seqres.txt.gz; curl -sf -O {BP}derived_data/index/entries.idx; curl -sf -O {BP}derived_data/index/resolu.idx; ls -la; curl -sf -o 1vsr.cif.gz {BP}data/structures/divided/mmCIF/vs/1vsr.cif.gz; ls -la 1vsr.cif.gz'))
    o=[];
    for r in gzip.open('pdb_seqres.txt.gz','rt').read().split('>')[1:]:
        h_,q_=r.split('\n',1); q_=q_.strip()
        if 'mol:protein' in h_ and 40<=len(q_)<=700 and q_.count('X')<.1*len(q_): o.append((h_.split()[0],q_,h_.split('  ',1)[-1]))
except Exception:
    __import__("builtins").print("cell 30 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 31
o=[]
for r in gzip.open('pdb_seqres.txt.gz','rt').read()[1:].split('\n>'):
    h_,_,q_=r.partition('\n'); q_=q_.strip()
    if 'mol:protein' in h_ and 40<=len(q_)<=700 and q_.count('X')<.1*len(q_): o.append((h_.split()[0],q_,h_.split('  ',1)[-1]))
print(len(o)); open('p.fa','w').write(''.join(f'>{a}\n{b}\n' for a,b,_ in o)); PT={a:t for a,b,t in o}; PS={a:b for a,b,t in o}
pickle.dump((PT,PS),open('names.pkl','wb'))
print(sh('mmseqs easy-linclust p.fa c30 tmp --min-seq-id 0.3 -c 0.8 --cov-mode 1 --threads 3 -v 1; cut -f1 c30_cluster.tsv | sort -u | wc -l; wc -l c30_cluster.tsv'))
for pat in ('endonuclease','Vsr|very short','Holliday junction resolvase|archaeal Holliday|Hjc'):
    x=[k for k,t in PT.items() if re.search(pat,t,re.I)]; print(pat,len(x),[(k,PT[k][:60]) for k in x[:6]])

# ---- step 32
import subprocess,sys,shutil
print(sys.executable, shutil.which('colabfold_batch'))
r=subprocess.run('colabfold_batch --help | head -70; python -c "import jax,colabfold,alphafold;print(jax.__version__,jax.devices())"',shell=True,capture_output=True,text=True); print(r.stdout[-5000:],r.stderr[-1500:])

# ---- step 34
res={}
for l in open('resolu.idx'):
    w=l.split(';'); 
    if len(w)==2:
        try: v=float(w[1]); res[w[0].strip().lower()]=v if v>0 else 9
        except: pass
tot=collections.Counter()
for l in gzip.open('pdb_seqres.txt.gz','rt'):
    m=re.match(r'>(\w{4})_\S+ mol:\w+ length:(\d+)',l)
    if m: tot[m.group(1)]+=int(m.group(2))
cl=collections.defaultdict(list)
for l in open('c30_cluster.tsv'): a,b=l.split(); cl[a].append(b)
pick=[]
for r,m in cl.items():
    Lr=len(PS[r]); best=min(m,key=lambda x:(tot[x[:4]]>4000, max(res.get(x[:4],9),1.8)+ (tot[x[:4]]/4000) + (1-min(1,len(PS[x])/Lr))*2)); pick.append(best)
open('pick.txt','w').write('\n'.join(pick)); print(len(pick),np.quantile([tot[x[:4]] for x in pick],[.5,.9,.99]),np.quantile([res.get(x[:4],9) for x in pick],[.1,.5,.9]))
open(STR_WORK+'/mobility/s/pdbget.py','w').write(r'''
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')
import os,gzip,sys,time,urllib.request
from multiprocessing import Pool
D=STR_WORK+'/mobility/pdb/ch/'; os.makedirs(D,exist_ok=True); BP='https://pdbsnapshots.s3.us-west-2.amazonaws.com/20260101/pub/pdb/data/structures/divided/mmCIF/'
def one(k):
    pdb,ch=k.split('_',1); f=D+k+'.pdb'
    if os.path.exists(f): return 1
    try:
        for a in range(3):
            try: t=gzip.decompress(urllib.request.urlopen(f'{BP}{pdb[1:3]}/{pdb}.cif.gz',timeout=60).read()).decode('utf8','replace'); break
            except Exception as e: err=e; time.sleep(1)
        else: return repr(err)[:60]
        i=t.index('_atom_site.group_PDB'); L=t[i:].split('\n'); cols=[]; j=0
        while L[j].startswith('_atom_site.'): cols.append(L[j].strip()[11:]); j+=1
        ix={c:q for q,c in enumerate(cols)}; ia,ic,ib,ir,ia2,im,iq=ix['label_atom_id'],ix['auth_asym_id'],ix['label_alt_id'],ix['label_comp_id'],ix['label_seq_id'],ix['pdbx_PDB_model_num'],ix['B_iso_or_equiv']; ox=ix['Cartn_x']; out=[]; n=0; m0=None
        for l in L[j:]:
            if l[:1]=='#': break
            if not (l.startswith('ATOM') or l.startswith('HETATM')): continue
            w=l.split()
            if w[ic]!=ch or w[ia] not in('N','CA','C','O','CB') or w[ib] not in('.','A') or w[ia2]=='.': continue
            m0=m0 or w[im]
            if w[im]!=m0: break
            n+=1; r=w[ir][:3]; r='MET' if r=='MSE' else r
            out.append('ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           %s'%(n%99999,w[ia],r,int(w[ia2])%9999,float(w[ox]),float(w[ox+1]),float(w[ox+2]),min(999,float(w[iq])),w[ia][0]))
        if n<150: return 'short'
        open(f,'w').write('\n'.join(out)+'\nEND\n'); return 1
    except Exception as e: return repr(e)[:60]
if __name__=='__main__':
    K=open(STR_WORK+'/mobility/pdb/pick.txt').read().split('\n'); t0=time.time(); import collections; c=collections.Counter()
    with Pool(24) as p:
        for i,r in enumerate(p.imap_unordered(one,K,chunksize=8)):
            c[str(r)]+=1
            if i%5000==0: print(i,round(time.time()-t0),c.most_common(3),flush=True)
    print(c.most_common(8),round(time.time()-t0))
''')

# ---- step 36
open(STR_WORK+'/mobility/s/sw.c','w').write(r'''
#include <string.h>
#include <stdlib.h>
// local alignment, match +1 mismatch -2 gap -3; o: i0,i1,j0,j1,matches,len
int sw(const char*a,int n,const char*b,int m,int*o){ int W=m+1; int*H=calloc((size_t)(n+1)*W,sizeof(int)); unsigned char*T=calloc((size_t)(n+1)*W,1); int best=0,bi=0,bj=0;
 for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){ int d=H[(i-1)*W+j-1]+((a[i-1]==b[j-1]&&a[i-1]!='N')?1:-2),u=H[(i-1)*W+j]-3,l=H[i*W+j-1]-3,h=0;unsigned char t=0; if(d>h){h=d;t=1;} if(u>h){h=u;t=2;} if(l>h){h=l;t=3;} H[i*W+j]=h;T[i*W+j]=t; if(h>best){best=h;bi=i;bj=j;} }
 int i=bi,j=bj,M=0,L=0; while(T[i*W+j]){ L++; if(T[i*W+j]==1){M+=a[i-1]==b[j-1];i--;j--;} else if(T[i*W+j]==2)i--; else j--; }
 o[0]=i;o[1]=bi;o[2]=j;o[3]=bj;o[4]=M;o[5]=L; free(H);free(T); return best; }
''')
print(sh('gcc -O3 -march=native -shared -fPIC -o '+STR_WORK+'/mobility/s/sw.so '+STR_WORK+'/mobility/s/sw.c'))
import ctypes; _sw=ctypes.CDLL(STR_WORK+'/mobility/s/sw.so')
def sw(a,b): o=(ctypes.c_int*6)(); s=_sw.sw(a.encode(),len(a),b.encode(),len(b),o); return (s,)+tuple(o)
def loadloci(fam=('TIGR02436',)):
    r=[]
    for f in os.listdir(STR_WORK+'/mobility/loci'):
        r+= [d for d in pickle.load(open((STR_WORK+'/mobility/loci/')+f,'rb')) if d['fam'] in fam]
    return pd.DataFrame(r)
print(sh(f'{sys.executable} {STR_WORK}/mobility/s/extract.py'))
TL=loadloci(); TL['genus']=P.genus.reindex(TL.asm).values; print(len(TL),TL.asm.nunique(),TL.genus.nunique())
def genus_run(ge,d,asms,thr=3):
    W_=f'{STR_WORK}/mobility/tmp/{re.sub("[^A-Za-z0-9]","_",str(ge))}'; os.makedirs(W_,exist_ok=True); seqs={}
    with open(W_+'/db.fa','w') as f:
        for a in asms:
            for n_,s in fna(a): seqs[(a,n_)]=s; f.write(f'>{a}|{n_}\n{s}\n')
    with open(W_+'/q.fa','w') as f:
        for r in d.itertuples(): f.write(f'>{r.Index}|L\n{r.seq[max(0,r.a-900):r.a]}\n>{r.Index}|R\n{r.seq[r.b:r.b+900]}\n')
    sh(f'cd {W_}; makeblastdb -in db.fa -dbtype nucl -out db >/dev/null; blastn -task blastn -reward 1 -penalty -1 -gapopen 2 -gapextend 1 -query q.fa -db db -evalue 1e-10 -perc_identity 70 -num_threads {thr} -max_target_seqs 200 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen" -out o.tsv')
    o=pd.read_csv(W_+'/o.tsv',sep='\t',header=None,names='q s id len qs qe ss se ev bit ql'.split()) if os.path.getsize(W_+'/o.tsv') else pd.DataFrame(columns='q s id len qs qe ss se ev bit ql'.split()); shutil.rmtree(W_)
    return o,seqs
os.makedirs(STR_WORK+'/mobility/tmp',exist_ok=True)
def empties(ge,d,asms):
    o,seqs=genus_run(ge,d,asms); out=[]
    if not len(o): return out
    o['i']=o.q.str.split('|').str[0].astype(int); o['side']=o.q.str[-1]
    o=o[o.len>=60]; Rg=dict(tuple(o[o.side=='R'].groupby(['i','s'])))
    for (i,s),lh in o[o.side=='L'].groupby(['i','s']):
        rh=Rg.get((i,s)); 
        if rh is None: continue
        r=d.loc[i]; a_,ctg=s.split('|',1); best=None
        for x in lh.itertuples():
            for y in rh.itertuples():
                p1=x.se>x.ss
                if p1!=(y.se>y.ss): continue
                # distance between the point where L ends and R begins, corrected for unaligned query ends
                D_=(y.ss-x.se) if p1 else (x.se-y.ss)
                exp=(x.ql-x.qe)+(r.b-r.a)+(y.qs-1)
                if D_<-60 or D_>exp-150 or D_>700: continue
                sc=x.bit+y.bit
                if best is None or sc>best[0]: best=(sc,x,y,p1,D_)
        if not best: continue
        sc,x,y,p1,D_=best; S_=seqs[(a_,ctg)]
        lo,hi=(min(x.se,y.ss)-500,max(x.se,y.ss)+500) if p1 else (min(x.se,y.ss)-500,max(x.se,y.ss)+500)
        E=S_[max(0,lo):hi]; E=E if p1 else rc(E)
        FLk=r.seq[max(0,r.a-900):r.a]; FR=r.seq[r.b:r.b+900]; l=sw(FLk,E); rr=sw(FR,E)
        out.append(dict(i=i,asm=r.asm,genus=ge,ctg=r.ctg,s=r.s,emp=a_,emp_ctg=ctg,lid=l[5]/max(l[6],1),llen=l[6],rid=rr[5]/max(rr[6],1),rlen=rr[6],ov=l[4]-rr[3],left_keep=len(FLk)-l[2],right_keep=rr[1],ins=(len(FLk)-l[2])+(r.b-r.a)+rr[1]+ (l[4]-rr[3] if l[4]>rr[3] else 0),tsd=E[rr[3]:l[4]] if l[4]>rr[3] else '',E=E,eL=l[4],eR=rr[3],dist=D_))
    return out
t0=time.time(); ge=TL.genus.value_counts().index[:3]; 
for x in ge: 
    d=TL[TL.genus==x]; as_=[a for a in P.index[P.genus==x] if os.path.exists(f'{STR_WORK}/mobility/fna/{a}.fna.gz')][:12]; o=pd.DataFrame(empties(x,d,as_)); print(x,len(d),len(as_),len(o),round(time.time()-t0)); 
    if len(o): z=o[(o.lid>.9)&(o.rid>.9)&(o.llen>60)&(o.rlen>60)]; print(z.ov.value_counts().sort_index().to_dict()); print(z[['llen','lid','rlen','rid','ov','left_keep','right_keep','ins','tsd','dist']].head(8).to_string())

# ---- step 39
import zipfile
zf=zipfile.ZipFile(STR_WORK+'/STR_prokaryotes_data_tables.zip')
A1=pd.read_csv(gzip.open(zf.open('STR_prokaryotes_data/3_Supplementary_Data/Supplementary_Data_1_all_genomes.csv.gz')),low_memory=False); print(A1.shape,A1.columns.tolist()[:40]); print(A1.iloc[0].astype(str).str[:80].to_dict())
f1=pd.read_csv(S+'/csv/finished_genome_repeat_counts.csv.gz',usecols=['index','spid']); pspid=f1.set_index('index').spid
tp=[panel[g] for g in gs['TIGR02436']]; gp_=[panel[g] for g in gs['GxxExxY']]; 
n=f1.spid.value_counts(); 
for lab,x in (('TIGR',tp),('Gxx',gp_)):
    k=pspid.reindex(x).dropna(); m=n.reindex(k); print(lab,len(k),'species with >=2 finished',(m>=2).sum(),'>=4',(m>=4).sum(),'sum capped 6',np.minimum(m-1,6).sum())

# ---- step 40
print(sh('curl -sf -m 600 -o '+STR_WORK+'/mobility/as.txt https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt; ls -la '+STR_WORK+'/mobility/as.txt; ls '+STR_WORK+'/mobility/pdb/ch | wc -l; ls '+STR_WORK+'/mobility/fna | wc -l'))
AS=pd.read_csv(STR_WORK+'/mobility/as.txt',sep='\t',skiprows=1,low_memory=False,usecols=lambda c:c.lstrip('#') in('assembly_accession','species_taxid','organism_name','assembly_level','contig_count','genome_size','ftp_path','scaffold_count','excluded_from_refseq')).rename(columns=lambda c:c.lstrip('#')).set_index('assembly_accession'); print(AS.shape)
A1s=A1.set_index('assembly').species; print(A1.source.value_counts().to_dict())
tsp=pspid.reindex(tp).dropna(); cand=A1[A1.species.isin(set(tsp))&A1.assembly.isin(AS.index)]; cand=cand[~cand.assembly.isin(set(tp))]; cand['cc']=AS.contig_count.reindex(cand.assembly).astype(float).values
print(len(cand),cand.species.nunique()); 
cand['r']=np.random.default_rng(0).random(len(cand)); cand['comp']=cand.source.eq('complete'); cand=cand[(cand.comp)|(cand.cc<=150)]
sel=cand.sort_values(['comp','r'],ascending=[False,True]).groupby('species').head(6); print(len(sel),sel.species.nunique(),sel.comp.sum())

# ---- step 41
sel.to_csv(STR_WORK+'/mobility/strains.csv',index=False)
L=[l.split() for l in open(STR_WORK+'/mobility/dl.txt')]; prio=set(panel[g] for g in gs['TIGR02436']|gs['GxxExxY'])
l1=[x for x in L if x[0] in prio]; du=[x for x in L if x[0] not in prio]; dg=pd.Series([x[0] for x in du]); gn=P.genus.reindex(dg).values; keep=dg[pd.Series(gn).fillna('x').groupby(gn).cumcount().fillna(0)<1].tolist(); print(len(l1),len(du),len(keep))
u=lambda a:(lambda fp:f"{fp}/{fp.rsplit('/',1)[1]}_genomic.fna.gz")(AS.ftp_path[a].replace('ftp://','https://').rstrip('/'))
l2=[(a,u(a)) for a in sel.assembly]; ks=set(keep); l3=[x for x in du if x[0] in ks]
M=[]; i=0
full=l1+l2+l3; open(STR_WORK+'/mobility/dl2.txt','w').write('\n'.join(f'{a} {b}' for a,b in full)+'\n'); print(len(full))
open(STR_WORK+'/mobility/s/dl.py','w').write(r'''
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')
import os,time,threading,subprocess
from concurrent.futures import ThreadPoolExecutor
os.chdir(STR_WORK+'/mobility/fna')
for f in os.listdir('.'):
    if f.endswith('.tmp'): os.remove(f)
lock=threading.Lock(); nxt=[time.time()]
def slot():   # at most 150 requests a minute
    with lock: t=max(time.time(),nxt[0]); nxt[0]=t+60/150
    time.sleep(max(0,t-time.time()))
def get(l):
    a,u=l.split()
    if os.path.exists(a+'.fna.gz'): return 1
    for k in range(5):
        slot(); r=subprocess.run(['curl','-sf','-m','400','-o',a+'.tmp',u]).returncode
        if r==0 and subprocess.run(['gzip','-t',a+'.tmp']).returncode==0: os.rename(a+'.tmp',a+'.fna.gz'); return 1
        time.sleep(5*(k+1))
    return a
L=open(STR_WORK+'/mobility/dl2.txt').read().split('\n')[:-1]; t0=time.time()
with ThreadPoolExecutor(16) as ex: r=list(ex.map(get,L))
print(sum(x==1 for x in r),[x for x in r if x!=1][:20],round(time.time()-t0))
''')

# ---- step 43
x=open(STR_WORK+'/mobility/s/extract.py').read().replace("A=[a for a in A if not","A=[a for a in A if a in gi and not"); open(STR_WORK+'/mobility/s/extract.py','w').write(x)
print(sh(f'{sys.executable} {STR_WORK}/mobility/s/extract.py'))
AL=loadloci(('TIGR02436','GxxExxY','DUF559a','DUF559b','Avd')); print(AL.fam.value_counts().to_dict())
ok=(AL.ps==0)&AL.prot.str.endswith('*')&~AL.prot.str[:-1].str.contains(r'\*'); print('intact',ok.groupby(AL.fam).mean().round(3).to_dict()); AL=AL[ok].reset_index(drop=True); AL['prot']=AL.prot.str[:-1]
open(STR_WORK+'/mobility/all.faa','w').write(''.join(f'>{i}|{f}\n{p}\n' for i,f,p in zip(AL.index,AL.fam,AL.prot)))
print(AL.groupby('fam').prot.apply(lambda s:s.str.len().quantile([.05,.5,.95]).tolist()))
print(sh('cd '+STR_WORK+'/mobility; cat hmm/*.HMM > q.hmm; hmmsearch --cut_tc --tblout h.tbl --noali q.hmm all.faa > /dev/null; hmmsearch --noali --tblout h2.tbl -E 1e-3 q.hmm all.faa >/dev/null; grep -c . h.tbl; grep -v "^#" h2.tbl | head -2'))
rows=[l.split()[:6] for l in open(STR_WORK+'/mobility/h2.tbl') if l[0]!='#']; H2=pd.DataFrame(rows,columns='t a q qa ev sc'.split()); H2['fam']=H2.t.str.split('|').str[1]; H2['sc']=H2.sc.astype(float); print(pd.crosstab(H2.fam,H2.q)); print(H2.groupby(['fam','q']).sc.median())

# ---- step 45
AL['phylum']=P.phylum.reindex(AL.asm).values; AL['order']=P.order.reindex(AL.asm).values; AL['family']=P.family.reindex(AL.asm).values; AL['genus']=P.genus.reindex(AL.asm).values
IR=ctypes.CDLL(N+'/src/ir.so'); 
def ir(U,V):
    o=(ctypes.c_int*6)(); s=IR.ir(U.encode(),len(U),V.encode(),len(V),o); return (s,)+tuple(o)
tmp=[ir(s[max(0,a-150):a],s[b:b+150]) if s else (0,)*7 for s,a,b in zip(AL.seq,AL.a,AL.b)]
for k,c_ in enumerate(['irs','u0','u1','v0','v1','pairs','L']): AL[c_]=[t[k] for t in tmp]
AL['lu']=np.minimum(AL.a,150); AL['op']=AL.su&AL.sd
print(AL.groupby('fam').agg(n=('irs','size'),hp=('irs',lambda x:(x>=30).mean()),op=('op','mean'),gu=('gu','median'),gd=('gd','median'),gen=('genus','nunique')).round(3))
famset={'TIGR02436':['TIGR02436'],'GxxExxY':['GxxExxY'],'DUF559':['DUF559a','DUF559b']}
os.makedirs(STR_WORK+'/mobility/aln',exist_ok=True); CLU={}
for f,v in famset.items():
    x=AL[AL.fam.isin(v)&AL.prot.str.len().between(80,200)]; x=x.drop_duplicates('prot'); open(f'{STR_WORK}/mobility/aln/{f}.fa','w').write(''.join(f'>{i}\n{p}\n' for i,p in zip(x.index,x.prot)))
    sh(f'cd {STR_WORK}/mobility/aln; mmseqs easy-cluster {f}.fa {f}_c70 tmp --min-seq-id 0.7 -c 0.8 --threads 3 -v 1; mmseqs easy-cluster {f}.fa {f}_c50 tmp --min-seq-id 0.5 -c 0.8 --threads 3 -v 1')
    c7=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c70_cluster.tsv',sep='\t',header=None); c5=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c50_cluster.tsv',sep='\t',header=None); CLU[f]=c7; print(f,len(x),'c70',c7[0].nunique(),'c50',c5[0].nunique()); big=c5[0].value_counts().head(6); print([(int(k),int(v),AL.asm[k],P.organism_name[AL.asm[k]],len(AL.prot[k]),int(AL.irs[k])) for k,v in big.items()])

# ---- step 47
del G,z,zs,o,X,Xb,Xd,M; import gc as _gc; _gc.collect()
AL.to_pickle(STR_WORK+'/mobility/AL_part.pkl')
for f in famset:
    c5=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c50_cluster.tsv',sep='\t',header=None); c7=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c70_cluster.tsv',sep='\t',header=None); big=c5[0].value_counts().head(6); print(f,len(c5),'c70',c7[0].nunique(),'c50',c5[0].nunique(),[(int(k),int(v),P.organism_name[AL.asm[k]],len(AL.prot[k]),int(AL.irs[k])) for k,v in big.items()])
print(sh('free -g | head -2'))
# alignment per family from cluster representatives at 70% identity, both long rendition for trees and a3m for AlphaFold
ps=[sbp.Popen(f'cd {STR_WORK}/mobility/aln; mafft --thread 1 --retree 2 --maxiterate 0 --quiet {f}_c70_rep_seq.fasta > {f}_c70.aln',shell=True) for f in famset]; print([p.wait() for p in ps])
def rfa(f): 
    d={}
    for r in open(f).read().split('>')[1:]: h_,q_=r.split('\n',1); d[h_.split()[0]]=q_.replace('\n','')
    return d
def a3m(f,qid,out):
    a=rfa(f'{STR_WORK}/mobility/aln/{f}_c70.aln'); q=a[qid]; keep=np.array([c!='-' for c in q]); L=[f'>{qid}\n{q.replace("-","")}']
    for k,s in a.items():
        if k==qid: continue
        t=''.join(c if m else c.lower() for c,m in zip(s,keep) if m or c!='-'); 
        cov=sum(c!='-' for c,m in zip(s,keep) if m)/keep.sum()
        if cov>.6: L.append(f'>{k}\n{t}')
    open(out,'w').write('\n'.join(L)+'\n'); return len(L)
print({f:(len(rfa(f'{STR_WORK}/mobility/aln/{f}_c70.aln')),) for f in famset})

# ---- step 48
try:
    os.makedirs(STR_WORK+'/mobility/af/in',exist_ok=True)
    PT,PS=pickle.load(open(STR_WORK+'/mobility/pdb/names.pkl','rb')); bt=PS['2rld_A'].replace('X','M'); print(len(bt),bt)
    for f,q_ in (('GxxExxY',8495),('GxxExxY',3577),('GxxExxY',101),('DUF559',1555),('DUF559',5156),('DUF559',6197)): print(f,q_,AL.prot[q_],a3m(f,str(q_),f'{STR_WORK}/mobility/af/in/{f}_{q_}.a3m'))
    # validation target with a known crystal structure, no template given
except Exception:
    __import__("builtins").print("cell 48 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 49
import time,subprocess,os
time.sleep(20)
r=subprocess.run('nice -n 3 colabfold_batch --data '+STR_WORK+'/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 256:512 --sort-queries-by length '+STR_WORK+'/mobility/af/in '+STR_WORK+'/mobility/af/out > '+STR_WORK+'/mobility/af/log 2>&1; tail -5 '+STR_WORK+'/mobility/af/log',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 50
PT,PS=pickle.load(open(STR_WORK+'/mobility/pdb/names.pkl','rb')); bt=PS['2rld_A'].replace('X','M'); del PT,PS; _gc.collect(); os.makedirs(STR_WORK+'/mobility/af/in2',exist_ok=True)
rep={f:pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c70_cluster.tsv',sep='\t',header=None).set_index(1)[0] for f in famset}; AFQ={}
for f,q_ in (('GxxExxY',3577),('GxxExxY',101),('DUF559',1555),('DUF559',5156),('DUF559',6197)):
    r_=int(rep[f][q_]); AFQ[f'{f}_{r_}']=r_; print(f,q_,r_,P.organism_name[AL.asm[r_]],AL.prot[r_],a3m(f,str(r_),f'{STR_WORK}/mobility/af/in2/{f}_{r_}.a3m'))
open(STR_WORK+'/mobility/aln/bt.fa','w').write('>bt\n'+bt+'\n'); sh('cd '+STR_WORK+'/mobility/aln; mafft --thread 2 --quiet --add bt.fa TIGR02436_c70.aln > BT_c70.aln'); print('bt',a3m('BT','bt',STR_WORK+'/mobility/af/in2/BT0352_2rld.a3m'))
print(sh('ls '+STR_WORK+'/mobility/af/in2 '+STR_WORK+'/mobility/af/in; tail -3 '+STR_WORK+'/mobility/af/log; curl -s https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/little_endian/ | sed "s/<[^>]*>//g"'))

# ---- step 53
print(sh(f'{sys.executable} {STR_WORK}/mobility/s/extract.py; cat {STR_WORK}/mobility/af/log; ls {STR_WORK}/mobility/fna | wc -l; ls {STR_WORK}/mobility/pdb/ch | wc -l'))
allr=[d for f in os.listdir(STR_WORK+'/mobility/loci') for d in pickle.load(open((STR_WORK+'/mobility/loci/')+f,'rb'))]
AA=pd.DataFrame([{k:d.get(k) for k in ('asm','fam','ctg','s','e','st','ps','prot','i')} for d in allr]); print(len(AA),AA.asm.nunique()); 
AA=AA[(AA.ps==0)&AA.prot.str.endswith('*')&~AA.prot.str[:-1].str.contains(r'\*')]; AA['prot']=AA.prot.str[:-1]
for c_ in ('genus','family','order','class','phylum'): AA[c_]=P[c_].reindex(AA.asm).values
AA['fam2']=AA.fam.replace({'DUF559a':'DUF559','DUF559b':'DUF559'})
AA['ln']=AA.prot.str.len(); print(AA.groupby('fam2').agg(n=('ln','size'),g=('asm','nunique'),gen=('genus','nunique'),ph=('phylum','nunique'),ln=('ln','median')))
AA.to_pickle(STR_WORK+'/mobility/AA.pkl')

# ---- step 54
# sample: same genomes for every family; trees of equal size
rng=np.random.default_rng(1)
FM=['TIGR02436','GxxExxY','DUF559','IS200','IS66B','IS630','rpL20','rpL19','rpS13','rpL18','rpS11','rpL17']
os.makedirs(STR_WORK+'/mobility/tr',exist_ok=True); lines=[]; TS={}
def cdh(ix): return ix
for f in FM:
    x=AA[(AA.fam2==f)&AA.family.notna()&AA.phylum.notna()]; lo,hi=(80,200) if f!='IS630' else (150,400); x=x[x.ln.between(lo,hi)].drop_duplicates(['prot','genus'])
    # one random copy per genus per replicate, up to 300 genera
    for rep_ in range(3):
        y=x.sample(frac=1,random_state=rep_).groupby('genus').head(1); y=y.sample(min(300,len(y)),random_state=rep_); k=f'{f}_{rep_}'; TS[k]=y; open(f'{STR_WORK}/mobility/tr/{k}.fa','w').write(''.join(f'>{i}\n{p}\n' for i,p in zip(y.index,y.prot)))
        lines.append(k)
open(STR_WORK+'/mobility/tr/list','w').write('\n'.join(lines)); print(len(lines),{k:len(v) for k,v in TS.items() if k.endswith('_0')})
t0=time.time(); print(sh("cd "+STR_WORK+"/mobility/tr; cat list | xargs -P 4 -I{} sh -c 'mafft --auto --quiet --thread 1 {}.fa > {}.aln 2>/dev/null; trimal -in {}.aln -out {}.tr -gt 0.3 >/dev/null; FastTree -quiet -lg -gamma {}.tr > {}.nwk 2>/dev/null'; ls *.nwk | wc -l"),round(time.time()-t0))

# ---- step 55
import subprocess
r=subprocess.run('mv '+STR_WORK+'/mobility/af/in/*.a3m '+STR_WORK+'/mobility/af/in2/; nice -n 3 colabfold_batch --data '+STR_WORK+'/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 256:512 --recompile-padding 40 --sort-queries-by length '+STR_WORK+'/mobility/af/in2 '+STR_WORK+'/mobility/af/out > '+STR_WORK+'/mobility/af/log2 2>&1; tail -5 '+STR_WORK+'/mobility/af/log2',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 57
from ete3 import Tree as ET
par_b,bl_b,nm_b=tb; ixb={n:i for i,n in enumerate(nm_b) if n and n[:3] in('RS_','GB_')}
def sub_newick(tips,names):
    T_=prune(tb,tips); m=len(T_['par']); ch=[[] for _ in range(m)]; root=0
    for i in range(m):
        if T_['par'][i]>=0: ch[T_['par'][i]].append(i)
        else: root=i
    out={}
    for i in range(m-1,-1,-1):
        L_=T_['dep'][i]-(T_['dep'][T_['par'][i]] if T_['par'][i]>=0 else 0); lab=names[T_['tip'][i]] if i in T_['tip'] else ''
        out[i]=('('+','.join(out.pop(c_) for c_ in ch[i])+')' if ch[i] else '')+lab+f':{L_:.6f}'
    return out[root]+';'
def dmat(t,names):
    ix={n:i for i,n in enumerate(names)}; n=len(names); D_=np.zeros((n,n)); dist={}
    for nd in t.traverse('preorder'): dist[nd]=(dist[nd.up]+nd.dist) if nd.up else 0.
    rootd=np.array([0.]*n)
    for l in t: rootd[ix[l.name]]=dist[l]
    lv={}
    for nd in t.traverse('postorder'):
        if nd.is_leaf(): lv[nd]=[ix[nd.name]]
        else:
            g_=[lv.pop(c_) for c_ in nd.children]
            for a in range(len(g_)):
                for b in range(a+1,len(g_)):
                    A_,B__=np.array(g_[a]),np.array(g_[b]); v=rootd[A_][:,None]+rootd[B__][None]-2*dist[nd]; D_[np.ix_(A_,B__)]=v; D_[np.ix_(B__,A_)]=v.T
            lv[nd]=sum(g_,[])
    return D_
def fitchk(t,lab):
    codes=pd.factorize(pd.Series(lab))[0]; mp=dict(zip(lab.keys(),codes)); st=0; s_={}
    for nd in t.traverse('postorder'):
        if nd.is_leaf(): s_[nd]={mp[nd.name]}
        else:
            c_=[s_.pop(k) for k in nd.children]; cur=c_[0]
            for q_ in c_[1:]:
                i_=cur&q_
                if i_: cur=i_
                else: cur=cur|q_; st+=1
            s_[nd]=cur
    return st,len(set(codes))
def evalt(k):
    y=TS[k]; y=y[P.tip.reindex(y.asm).isin(ixb).values]; g=ET(open(f'{STR_WORK}/mobility/tr/{k}.nwk').read()); nn=[str(i) for i in y.index]; g.prune(nn,preserve_branch_length=True); g.set_outgroup(g.get_midpoint_outgroup()); h_=ET(sub_newick(P.tip[y.asm].values,nn)); r_=dict(k=k,n=len(nn))
    rf=g.robinson_foulds(h_,unrooted_trees=True); r_['nRF']=rf[0]/rf[1]
    A_,B__=dmat(g,nn),dmat(h_,nn); iu=np.triu_indices(len(nn),1); r_['rho']=stats.spearmanr(A_[iu],B__[iu])[0]
    # triplet agreement on random triples
    rg=np.random.default_rng(0); tr3=rg.integers(0,len(nn),(200000,3)); tr3=tr3[(tr3[:,0]!=tr3[:,1])&(tr3[:,1]!=tr3[:,2])&(tr3[:,0]!=tr3[:,2])]
    cl_=lambda M_:np.argmin(np.stack([M_[tr3[:,0],tr3[:,1]],M_[tr3[:,0],tr3[:,2]],M_[tr3[:,1],tr3[:,2]]],1),1); r_['triplet']=(cl_(A_)==cl_(B__)).mean()
    for lv in ('phylum','order'):
        lab=dict(zip(nn,y[lv])); s_,m_=fitchk(g,lab); v=list(lab.values()); pm=[]
        for j in range(10): rg.shuffle(v); pm.append(fitchk(g,dict(zip(nn,v)))[0])
        r_[lv+'_steps']=s_; r_[lv+'_k']=m_; r_[lv+'_RI']=(np.mean(pm)-s_)/(np.mean(pm)-(m_-1))
    # nearest neighbour in the gene tree from another order / phylum although a host of the same order is in the tree
    D1=A_+np.eye(len(nn))*1e9; nn1=D1.argmin(1)
    for lv in ('order','phylum'):
        v=y[lv].values; c_=pd.Series(v).map(pd.Series(v).value_counts()).values>=2; r_['nn_other_'+lv]=np.mean(v[nn1][c_]!=v[c_])
    return r_
import time; t0=time.time(); done=[k for k in lines if os.path.exists(f'{STR_WORK}/mobility/tr/{k}.nwk') and os.path.getsize(f'{STR_WORK}/mobility/tr/{k}.nwk')>100]; print(len(done)); r0=evalt('TIGR02436_0'); print(r0,round(time.time()-t0,1)); print(evalt('rpL20_0'))

# ---- step 59
import subprocess
open(STR_WORK+'/mobility/s/cf.py','w').write(r'''
# run ColabFold on the CPU: switch off bfloat16, which the CPU backend does not support
import sys
from alphafold.model import config
o=config.model_config
def mc(name):
    c=o(name)
    with c.unlocked():
        c.model.global_config.bfloat16=False
        if 'bfloat16_output' in c.model.global_config: c.model.global_config.bfloat16_output=False
    return c
config.model_config=mc
from colabfold.batch import main
sys.argv[0]='colabfold_batch'; main()
''')
import sys
r=subprocess.run(f'cd {STR_WORK}/mobility/af; grep -rn "bfloat16" $({sys.executable} -c "import alphafold,os;print(list(alphafold.__path__)[0])")/model/*.py | head; rm -rf out; nice -n 3 {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 256:512 --recompile-padding 40 --sort-queries-by length {STR_WORK}/mobility/af/in2 {STR_WORK}/mobility/af/out > {STR_WORK}/mobility/af/log2 2>&1; tail -5 {STR_WORK}/mobility/af/log2',shell=True,capture_output=True,text=True); print(r.stdout[-2500:])

# ---- step 61
t0=time.time(); EV=pd.DataFrame([evalt(k) for k in lines]); EV['fam']=EV.k.str.rsplit('_',n=1).str[0]; EV.to_csv(STR_WORK+'/mobility/tree_compare.csv',index=False)
print(EV.groupby('fam')[['n','nRF','rho','triplet','phylum_RI','order_RI','nn_other_order','nn_other_phylum']].mean().round(3).sort_values('triplet').to_string(),round(time.time()-t0))

# ---- step 62
import subprocess,sys
open(STR_WORK+'/mobility/s/cf.py','w').write(r'''
# run ColabFold on the CPU: bfloat16, which the CPU backend does not support, is switched off
import sys
import colabfold.batch as b
_r=b.run
def run(*a,**k): k['use_bfloat16']=False; return _r(*a,**k)
b.run=run
sys.argv[0]='colabfold_batch'; b.main()
''')
r=subprocess.run(f'cd {STR_WORK}/mobility/af; rm -rf out; nice -n 3 {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 256:512 --recompile-padding 40 --sort-queries-by length {STR_WORK}/mobility/af/in2 {STR_WORK}/mobility/af/out > {STR_WORK}/mobility/af/log2 2>&1; tail -5 {STR_WORK}/mobility/af/log2',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 63
LX=pd.DataFrame([d for d in allr if 'seq' in d]); del allr; _gc.collect()
for c_ in ('genus','family','order','class','phylum'): LX[c_]=P[c_].reindex(LX.asm).values
LX['fam2']=LX.fam.replace({'DUF559a':'DUF559','DUF559b':'DUF559'})
LX['intact']=(LX.ps==0)&LX.prot.str.endswith('*')&~LX.prot.str[:-1].str.contains(r'\*')
tmp=[ir(s[max(0,a-150):a],s[b:b+150]) for s,a,b in zip(LX.seq,LX.a,LX.b)]
for k,c_ in enumerate(['irs','u0','u1','v0','v1','pairs','L']): LX[c_]=[t[k] for t in tmp]
LX['lu']=np.minimum(LX.a,150); LX['hp']=LX.irs>=30
LX['es']=np.where(LX.hp,LX.a-LX.lu+LX.u0,LX.a); LX['ee']=np.where(LX.hp,LX.b+LX.v1,LX.b)
LX.to_pickle(STR_WORK+'/mobility/LX.pkl'); print(LX.groupby('fam2').agg(n=('hp','size'),hp=('hp','sum')))
# whole neighbourhood +-1 kb against each other
def ava(f,flank=600,thr=2):
    x=LX[(LX.fam2==f)&(LX.b-LX.a<700)&LX.genus.notna()]; W_=f'{STR_WORK}/mobility/ava_{f}'; os.makedirs(W_,exist_ok=True)
    with open(W_+'/a.fa','w') as h_:
        for i,s,a,b in zip(x.index,x.seq,x.a,x.b): h_.write(f'>{i}\n{s[max(0,a-flank):b+flank]}\n')
    sh(f'cd {W_}; makeblastdb -in a.fa -dbtype nucl -out a >/dev/null; blastn -task blastn -reward 1 -penalty -1 -gapopen 2 -gapextend 1 -word_size 14 -query a.fa -db a -evalue 1e-8 -perc_identity 75 -num_threads {thr} -max_target_seqs 3000 -max_hsps 1 -outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore sstrand" -out o.tsv')
    o=pd.read_csv(W_+'/o.tsv',sep='\t',header=None,names='q s id len qs qe ss se bit st'.split()); return o[(o.q<o.s)&(o.st=='plus')]
t0=time.time(); OV={}; OV['TIGR02436']=ava('TIGR02436'); print(len(OV['TIGR02436']),time.time()-t0)

# ---- step 65
print(time.time()-t0,len(OV['TIGR02436']))
def ann(o,FLK=600):
    o=o.copy(); 
    for t in 'qs':
        x=LX.loc[o[t]]; off=np.maximum(0,x.a-FLK).values
        o[t+'_es']=(x.es.values-off); o[t+'_ee']=(x.ee.values-off); o[t+'_a']=(x.a.values-off); o[t+'_b']=(x.b.values-off); o[t+'_n']=np.minimum(x.b.values+FLK,x.seq.str.len().values)-off
        for c_ in ('asm','genus','family','order','class','phylum','pu','pd','hp'): o[t+'_'+c_]=x[c_].values
    o['same_genus']=o.q_genus==o.s_genus; o['lvl']=np.select([o.q_asm==o.s_asm,o.q_genus==o.s_genus,o.q_family==o.s_family,o.q_order==o.s_order,o.q_class==o.s_class,o.q_phylum==o.s_phylum],['genome','genus','family','order','class','phylum'],'domain')
    # is the gene covered, and how far outside the element does the match go
    o['gene_cov']=(np.minimum(o.qe,o.q_b)-np.maximum(o.qs-1,o.q_a))/(o.q_b-o.q_a); o['el_cov']=(np.minimum(o.qe,o.q_ee)-np.maximum(o.qs-1,o.q_es))/(o.q_ee-o.q_es)
    o['ext5']=o.q_es-(o.qs-1); o['ext3']=o.qe-o.q_ee
    return o
o=ann(OV['TIGR02436']); g=o[(o.gene_cov>=.9)]; print(g.groupby('lvl').agg(n=('id','size'),id=('id','median')).round(1)); 
for th in (80,85,90,95): print(th,g[g.id>=th].lvl.value_counts().to_dict())
z=g[(g.lvl.isin(['family','order','class','phylum','domain']))&(g.el_cov>=.95)&g.q_hp&g.s_hp].sort_values('id',ascending=False); print(len(z)); print(z[['id','len','ext5','ext3','lvl','q_genus','s_genus','q_pu','q_pd','s_pu','s_pd']].head(25).to_string(max_colwidth=28))

# ---- step 67
def ava(f,flank=600,thr=2):
    x=LX[(LX.fam2==f)&(LX.b-LX.a<700)&LX.genus.notna()]; W_=f'{STR_WORK}/mobility/ava_{f}'; os.makedirs(W_,exist_ok=True)
    with open(W_+'/a.fa','w') as h_:
        for i,s,a,b in zip(x.index,x.seq,x.a,x.b): h_.write(f'>{i}\n{s[max(0,a-flank):b+flank]}\n')
    e=sh(f'cd {W_}; makeblastdb -in a.fa -dbtype nucl -out a >/dev/null; blastn -task megablast -word_size 16 -reward 1 -penalty -2 -gapopen 2 -gapextend 2 -query a.fa -db a -evalue 1e-10 -perc_identity 78 -num_threads {thr} -max_target_seqs 1000 -max_hsps 1 -outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore sstrand" -out o.tsv')
    o=pd.read_csv(W_+'/o.tsv',sep='\t',header=None,names='q s id len qs qe ss se bit st'.split()); return o[(o.q<o.s)&(o.st=='plus')]
t0=time.time()
for f in ('TIGR02436','GxxExxY','DUF559'): OV[f]=ava(f); print(f,len(OV[f]),round(time.time()-t0),flush=True)
OA={f:ann(OV[f]) for f in OV}
for f,o in OA.items():
    g=o[(o.gene_cov>=.9)]; print(f,g.groupby('lvl').agg(n=('id','size'),id=('id','median')).round(1).T.to_string())
    for th in (80,85,90,95): print(th,g[g.id>=th].lvl.value_counts().to_dict())

# ---- step 68
import subprocess,sys,time
t0=time.time()
while time.time()-t0<240 and subprocess.run('pgrep -f s/pdbget.py',shell=True,capture_output=True).stdout: time.sleep(5)
r=subprocess.run(f'cd {STR_WORK}/mobility/af; rm -rf out; nice -n 2 {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 128:256 --recompile-padding 40 --sort-queries-by length {STR_WORK}/mobility/af/in2 {STR_WORK}/mobility/af/out > {STR_WORK}/mobility/af/log2 2>&1; grep -v onednn {STR_WORK}/mobility/af/log2 | tail -5',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 70
try:
    def ctx(o): return (o.q_pu+'|'+o.q_pd)==(o.s_pu+'|'+o.s_pd)
    rows=[]
    for f,o in OA.items():
        g=o[(o.gene_cov>=.9)&o.q_hp&o.s_hp].copy(); rm5=g.q_es; rm3=g.q_n-g.q_ee
        g['room']=(np.minimum(g.q_es,g.s_es)>=250)&(np.minimum(g.q_n-g.q_ee,g.s_n-g.s_ee)>=250); g=g[g.room]
        g['kind']=np.select([(g.ext5>200)&(g.ext3>200),(g.ext5<=60)&(g.ext3<=60)&(g.el_cov>=.8)],['flanks similar','element only'],'one flank or partial'); g['same_ctx']=ctx(g)
        print('##',f,len(g)); print(pd.crosstab(g.lvl,g.kind)); m=g[g.kind=='element only']; print('element only: same named neighbours',m.same_ctx.mean().round(3),'id quantiles',m.id.quantile([.1,.5,.9]).round(1).tolist())
        print(' ext5',m.ext5.quantile([.1,.25,.5,.75,.9]).tolist(),'ext3',m.ext3.quantile([.1,.25,.5,.75,.9]).tolist(),'both within 10',((m.ext5.abs()<=10)&(m.ext3.abs()<=10)).mean().round(3))
        m2=m[~m.same_ctx&(m.lvl!='genome')]; print(' between genomes, different neighbours',len(m2),'loci',len(set(m2.q)|set(m2.s)),'genera',len(set(m2.q_genus)|set(m2.s_genus)),m2.lvl.value_counts().to_dict(),'id>=90',(m2.id>=90).sum())
        OA[f+'_g']=g
except Exception:
    __import__("builtins").print("cell 70 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 71
OG={}; summ=[]
for f in ('TIGR02436','GxxExxY','DUF559'):
    o=OA[f]; g=o[(o.gene_cov>=.9)&o.q_hp&o.s_hp].copy(); g=g[(np.minimum(g.q_es,g.s_es)>=250)&(np.minimum(g.q_n-g.q_ee,g.s_n-g.s_ee)>=250)]; g['same_ctx']=ctx(g)
    g['kind']=np.select([(g.ext5>200)&(g.ext3>200),(g.ext5<=60)&(g.ext3<=60)&(g.el_cov>=.8)],['flanks similar','element only'],'partial'); OG[f]=g
    d=g[~g.same_ctx&(g.lvl!='genome')&(g.kind!='flanks similar')]; w=g[~g.same_ctx&(g.lvl=='genome')]
    for lab,x in (('between genomes',d),('within a genome',w)):
        if not len(x): continue
        e=np.r_[x.ext5.values,x.ext3.values]; summ.append((f,lab,len(x),len(set(x.q)|set(x.s)),len(set(x.q_genus)|set(x.s_genus)),(e<=10).mean(),((e<=10)&(e>=-30)).mean(),(abs(e)<=10).mean(),np.median(e),(x.kind=='element only').mean(),(x[x.kind=='element only'].id>=90).sum(),x[x.kind=='element only'].id.max()))
print(pd.DataFrame(summ,columns='fam where pairs loci genera end_by_10_outside within_-30_10 within10 median elemonly n_id90 maxid'.split()).round(3).to_string())
for f in ('GxxExxY','DUF559'): g=OG[f]; print(f,pd.crosstab(g.lvl,g.kind).to_string())
m=OG['TIGR02436']; m=m[(m.kind=='element only')&~m.same_ctx]; cols=['id','len','ext5','ext3','lvl','q_genus','s_genus','q_pu','q_pd','s_pu','s_pd']
print(m[m.lvl.isin(['family','order','class','phylum','domain'])].sort_values('id',ascending=False)[cols].head(16).to_string(max_colwidth=26)); print(m[m.lvl=='genus'].sort_values('id',ascending=False)[cols].head(14).to_string(max_colwidth=26)); print(m[m.lvl=='genome'].sort_values('id',ascending=False)[cols].head(10).to_string(max_colwidth=26))

# ---- step 72
import subprocess,sys,time
r=subprocess.run(f'cd {STR_WORK}/mobility/af; rm -rf out; XLA_PYTHON_CLIENT_PREALLOCATE=false {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 1 --num-recycle 1 --max-msa 64:128 --recompile-padding 40 --sort-queries-by length {STR_WORK}/mobility/af/in2 {STR_WORK}/mobility/af/out > {STR_WORK}/mobility/af/log2 2>&1; grep -v onednn {STR_WORK}/mobility/af/log2 | tail -5',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 73
def drep(sl,es,sr,ee,k0=6,w=15):
    # longest exact direct repeat s[x-k:x]==s[y:y+k], x near the left end, y near the right end
    best=(0,None,None)
    L_={}
    for x in range(max(k0,es-w),es+w+1):
        for k in range(k0,13):
            if x-k>=0: L_.setdefault(sl[x-k:x],x)
    for y in range(ee-w,ee+w+1):
        for k in range(12,k0-1,-1):
            t=sr[y:y+k]
            if len(t)==k and t in L_ and 'N' not in t:
                if k>best[0]: best=(k,L_[t],y,t)
                break
    return best
def simple(t): return any(t[i:]==t[:-i] for i in (1,2,3) if i<len(t)) 
rg=np.random.default_rng(3); T_=[]
for f in ('TIGR02436','GxxExxY','DUF559'):
    x=LX[(LX.fam2==f)&LX.hp&LX.genus.notna()&(LX.es>=60)]
    for ge,d in x.groupby('genus'):
        ix=d.index.values; pm=np.roll(ix,1) if len(ix)>1 else None
        for j,i in enumerate(ix):
            r=d.loc[i]; b=drep(r.seq,r.es,r.seq,r.ee)
            if pm is not None: q_=d.loc[pm[j]]; n_=drep(r.seq,r.es,q_.seq,q_.ee)
            else: n_=(np.nan,)
            T_.append((f,ge,r.phylum,i,b[0],b[1],b[2],b[3] if b[0] else '',n_[0],n_[3] if n_[0] and n_[0]==n_[0] else ''))
T_=pd.DataFrame(T_,columns='fam genus phylum i k x y t k0 t0'.split()); T_['ok']=(T_.k>=7)&~T_.t.map(lambda t:simple(t) if t else True); T_['ok0']=(T_.k0>=7)&~T_.t0.map(lambda t:simple(t) if t else True)
print(T_[T_.k0.notna()].groupby('fam')[['ok','ok0']].agg(['mean','sum']).round(4)); 
a=T_[T_.k0.notna()].groupby(['fam','genus']).agg(ph=('phylum','first'),n=('ok','size'),ok=('ok','sum'),ok0=('ok0','sum')); print(a[(a.n>=5)&(a.ok>=3)].sort_values('ok',ascending=False).head(30).to_string())
print(T_[T_.ok].groupby('fam').t.apply(lambda s:s.value_counts().head(12).to_dict()).to_string())
print(P[P.genus.isin(['Cyanobacterium'])].organism_name.tolist())

# ---- step 74
pr_=sbp.Popen(f'cd {STR_WORK}/mobility; {sys.executable} s/strain.py 2 > strain.log 2>&1',shell=True)
T2=[]; rg=np.random.default_rng(3)
for f in ('TIGR02436','GxxExxY','DUF559'):
    x=LX[(LX.fam2==f)&LX.hp&LX.genus.notna()&(LX.es>=60)]
    for w in (3,6):
      for ge,d in x.groupby('genus'):
        ix=d.index.values
        if len(ix)<2: continue
        pm=np.roll(ix,1)
        for j,i in enumerate(ix):
            r=d.loc[i]; q_=d.loc[pm[j]]; b=drep(r.seq,r.es,r.seq,r.ee,5,w); n_=drep(r.seq,r.es,q_.seq,q_.ee,5,w); T2.append((f,w,ge,r.phylum,b[0],n_[0]))
T2=pd.DataFrame(T2,columns='fam w genus phylum k k0'.split())
for k in (6,7,8): T2[f'o{k}']=T2.k>=k; T2[f'n{k}']=T2.k0>=k
print(T2.groupby(['fam','w'])[['o6','n6','o7','n7','o8','n8']].mean().round(4)); print(T2[(T2.w==6)&(T2.fam=='TIGR02436')].groupby('phylum').agg(n=('k','size'),o7=('o7','mean'),n7=('n7','mean')).query('n>=40').round(3))

# ---- step 77
import subprocess,sys,time
r=subprocess.run(f'pkill -f s/cf.py; sleep 1; cd {STR_WORK}/mobility/af; rm -rf out; {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 128:256 --recompile-padding 40 --sort-queries-by length {STR_WORK}/mobility/af/in2 {STR_WORK}/mobility/af/out > {STR_WORK}/mobility/af/log2 2>&1; tail -5 {STR_WORK}/mobility/af/log2',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 78
import subprocess,sys,time
r=subprocess.run(f'cd {STR_WORK}/mobility/af; rm -rf out; {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --max-msa 128:256 --recompile-padding 40 --sort-queries-by length {STR_WORK}/mobility/af/in2 {STR_WORK}/mobility/af/out > {STR_WORK}/mobility/af/log2 2>&1; tail -5 {STR_WORK}/mobility/af/log2',shell=True,capture_output=True,text=True); print(r.stdout[-1500:])

# ---- step 79
# protein pairs: is the element protein more alike than the hosts' ribosomal proteins?
from Bio.Align import PairwiseAligner, substitution_matrices
al=PairwiseAligner(); al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='global'; al.end_gap_score=-0.5
def pid(a,b):
    r=al.align(a,b)[0]; m=n_=0
    for (i0,i1),(j0,j1) in zip(*r.aligned): m+=sum(x==y for x,y in zip(a[i0:i1],b[j0:j1])); n_+=i1-i0
    return 100*m/max(n_,1),n_
rp=AA[AA.fam2.str.startswith('rp')].drop_duplicates(['asm','fam2']).pivot(index='asm',columns='fam2',values='prot')
def rpid(a,b):
    if a not in rp.index or b not in rp.index: return np.nan
    v=[(pid(x,y)) for x,y in zip(rp.loc[a],rp.loc[b]) if isinstance(x,str) and isinstance(y,str)]; return sum(p*n_ for p,n_ in v)/sum(n_ for p,n_ in v) if len(v)>=4 else np.nan
# all-against-all protein search
FQ=['TIGR02436','GxxExxY','DUF559','IS200','IS66B']; HT={}
for f in FQ:
    x=AA[(AA.fam2==f)&AA.ln.between(70,250)&AA.family.notna()].drop_duplicates(['asm','prot']); open(STR_WORK+'/mobility/p.fa','w').write(''.join(f'>{i}\n{p}\n' for i,p in zip(x.index,x.prot)))
    sh('cd '+STR_WORK+'/mobility; diamond makedb --in p.fa -d p --quiet; diamond blastp -q p.fa -d p -o p.tsv --quiet --very-sensitive -k 3000 -e 1e-10 --id 50 --query-cover 85 --subject-cover 85 --threads 2 -f 6 qseqid sseqid pident length')
    h_=pd.read_csv(STR_WORK+'/mobility/p.tsv',sep='\t',header=None,names='q s id len'.split()); h_=h_[h_.q<h_.s]; 
    for t in 'qs':
        for c_ in ('asm','genus','family','order','class','phylum'): h_[t+'_'+c_]=AA[c_].loc[h_[t]].values
    HT[f]=(h_[h_.q_family!=h_.s_family],len(x)); print(f,len(x),len(h_),len(HT[f][0]),flush=True)

# ---- step 81
OS=pd.read_pickle(STR_WORK+'/mobility/strain_sites.pkl'); X_=LX[['fam2','asm','genus','phylum','a','b','es','ee','hp','gu','gd','pu','pd','su','sd','intact']]; OS=OS.join(X_,on='i')
OS['ins']=OS.left_keep+(OS.b-OS.a)+OS.right_keep+np.maximum(OS.ov,0)
E1=OS[(OS.state=='empty')&(OS.lid>=.93)&(OS.rid>=.93)&(OS.llen>=100)&(OS.rlen>=100)&(OS.left_keep>=0)].copy(); print(len(E1),E1.i.nunique(),E1.sp.nunique()); print(E1.groupby('fam2').agg(pairs=('i','size'),loci=('i','nunique'),sp=('sp','nunique'),hp=('hp','mean')))
# one row per locus: the relative with the best flanks
E2=E1.assign(sc=E1.lid*E1.llen+E1.rid*E1.rlen).sort_values('sc',ascending=False).drop_duplicates('i'); E2['d5']=(E2.a-E2.left_keep)-E2.es; E2['d3']=(E2.b+E2.right_keep)-E2.ee
E2['cls']=np.select([E2.ov.between(2,30),E2.ov.between(-3,1),E2.ov<-3],['direct repeat','clean junction','other sequence at the empty site'],'>30'); 
for f,d in E2.groupby('fam2'):
    print('##',f,len(d),d.cls.value_counts().to_dict()); print(' ov counts',d[d.ov.between(-12,20)].ov.astype(int).value_counts().sort_index().to_dict()); d1=d[d.hp&(d.ins<1500)]; print(' ins length',d1.ins.quantile([.1,.25,.5,.75,.9]).tolist(),'start vs arm',d1.d5.quantile([.1,.25,.5,.75,.9]).tolist(),'end vs arm',d1.d3.quantile([.1,.25,.5,.75,.9]).tolist())
z=E2[(E2.ov>=5)&(E2.ov<=30)&(E2.ins<1500)]; print(z[['fam2','sp','hp','ov','over','ins','d5','d3','pu','pd']].sort_values('sp').to_string(max_colwidth=26)); print(sh('grep -v oneDNN '+STR_WORK+'/mobility/af/log2 | tail -2 | cut -c1-200'))

# ---- step 82
E2['left']=[e[int(l):int(r)] if r>l else '' for e,l,r in zip(E2.E,E2.eL,E2.eR)]; E2['ll']=E2.left.str.len()
t=E2[(E2.fam2=='TIGR02436')&E2.hp]; print('kept bases at the empty site',t.ll.quantile([.1,.25,.5,.75,.9]).tolist(),len(t))
def selfpair(s):
    n=len(s)//2; return ir(s[:n],s[-n:])[0] if n>=8 else 0
rg=np.random.default_rng(0)
def shuf(s): a=list(s); rg.shuffle(a); return ''.join(a)
def sim(q_,ref): return max(sw(q_,ref)[0],sw(rc(q_),ref)[0]) if q_ else 0
out=[]
for f,d in E2[E2.hp&E2.ll.between(20,300)].groupby('fam2'):
    sq=d.seq if 'seq' in d else LX.seq.loc[d.i]; arms=[s[max(0,int(es)-10):int(a)]+'NNNN'+s[int(b):int(ee)+10] for s,es,a,b,ee in zip(LX.seq.loc[d.i],d.es,d.a,d.b,d.ee)]; ar2=arms[1:]+arms[:1]
    s1=[sim(x,y) for x,y in zip(d.left,arms)]; s0=[sim(x,y) for x,y in zip(d.left,ar2)]; p1=[selfpair(x)/len(x) for x in d.left]; p0=[selfpair(shuf(x))/len(x) for x in d.left]
    # intergenic control: gaps between adjacent genes of the same length elsewhere are not at hand, so shuffles serve
    print(f,len(d),'similar to own arms (score>=20)',np.mean(np.array(s1)>=20).round(3),'to another copy',np.mean(np.array(s0)>=20).round(3),'| self pairing per base',np.median(p1).round(3),'shuffled',np.median(p0).round(3),'strong (score>=20)',np.mean([selfpair(x)>=20 for x in d.left]).round(3),np.mean([selfpair(shuf(x))>=20 for x in d.left]).round(3))
    out.append(d.assign(sim=s1,pair=[selfpair(x) for x in d.left]))
Z=pd.concat(out); 
for r in Z[(Z.fam2=='TIGR02436')].sample(14,random_state=2).itertuples(): print(r.sp,'|',r.pu[:25],'|',r.pd[:25],'|',r.ll,r.sim,r.pair,r.left[:130])
print('distance to neighbours in filled vs empty: position relative to gap', (t.gu-t.left_keep).describe().round().to_dict())

# ---- step 83
try:
    print(LX.shape, LX.columns.tolist()); print(AA.shape,AA.columns.tolist()); print({k:(type(v),getattr(v,'shape',None)) for k,v in HT.items()}); print(list(HT.values())[0].head())
except Exception:
    __import__("builtins").print("cell 83 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 84
print([type(x).__name__+str(getattr(x,'shape','')) for x in HT['TIGR02436']]); print(HT['TIGR02436'][0] if not hasattr(HT['TIGR02436'][0],'head') else HT['TIGR02436'][0].head(3)); print(HT['TIGR02436'][1].head(3) if hasattr(HT['TIGR02436'][1],'head') else str(HT['TIGR02436'][1])[:300])
print(LX.fam2.value_counts(), AA.fam2.value_counts()); print(E2.columns.tolist()); import inspect
for f in (rpid,rp,ava,ir,sw,ann,drep,pid): 
    print('--',type(f), str(f)[:200]); 
    try: print(inspect.getsource(f)[:600])
    except Exception as e: pass
print([k for k in globals() if not k.startswith('_')][-90:])

# ---- step 85
import subprocess
print(subprocess.run("cp "+STR_WORK+"/mobility/strain_sites.pkl "+STR_WORK+"/mobility/strain_sites_1.pkl; cd "+STR_WORK+"/mobility && python -I s/strain.py 2 2>&1 | tail -5",shell=True,capture_output=True,text=True).stdout)

# ---- step 86
h=HT['TIGR02436'][0]; print(h.columns.tolist()); print(h.head(3).T)
memo={}
def rpc(a,b):
    k=(a,b) if a<b else (b,a)
    if k not in memo: memo[k]=rpid(*k)
    return memo[k]
import time; t0=time.time()
TRB={}
for f,(h,n) in HT.items():
    c_='pident' if 'pident' in h else [c for c in h.columns if 'id' in c][0]
    x=h.sort_values(c_,ascending=False).drop_duplicates('q').copy(); x['rp']=[rpc(a,b) for a,b in zip(x.q_asm,x.s_asm)]; x['id_']=x[c_]
    x['lvl']=np.select([x.q_family==x.s_family,x.q_order==x.s_order,x.q_class==x.s_class,x.q_phylum==x.s_phylum],['family','order','class','phylum'],'kingdom'); TRB[f]=x
    y=x.dropna(subset=['rp']); y=y.assign(ex=y.id_>y.rp)
    print(f,n,len(x),'median id',y.id_.median(),'rp',round(y.rp.median(),1),'exceeds',round(y.ex.mean(),3),y.groupby('lvl').ex.agg(['size','sum']).T.to_dict(),round(time.time()-t0))

# ---- step 88
import inspect
RP=['rpL17','rpL19','rpL18','rpL20','rpS13']
hostset=set(AA[AA.fam2.isin(['TIGR02436','GxxExxY'])].asm)
wd=STR_WORK+'/mobility/rpava'; os.makedirs(wd,exist_ok=True); CT={}
meta=AA[['asm','genus','family','order','class','phylum']]
for f in RP:
    a=AA[(AA.fam2==f)&AA.asm.isin(hostset)&AA.family.notna()].drop_duplicates('asm')
    with open(f'{wd}/{f}.fa','w') as g_: g_.writelines(f'>{i}\n{s}\n' for i,s in zip(a.index,a.prot))
    sh(f'cd {wd}; diamond makedb --in {f}.fa -d {f} --quiet; diamond blastp -q {f}.fa -d {f} -o {f}.tsv --very-sensitive -k 3000 -e 1e-5 --id 20 --query-cover 60 --subject-cover 60 --threads 2 --quiet -f 6 qseqid sseqid pident length')
    x=pd.read_csv(f'{wd}/{f}.tsv',sep='\t',header=None,names=['q','s','id','len']); 
    for t in 'qs': x=x.join(meta.add_prefix(t+'_'),on=t)
    x=x[x.q_family!=x.s_family]; x=x.sort_values('id',ascending=False).drop_duplicates('q')
    x['lvl']=np.select([x.q_order==x.s_order,x.q_class==x.s_class,x.q_phylum==x.s_phylum],['order','class','phylum'],'kingdom')
    def r5(a_,b_):
        if a_ not in rp.index or b_ not in rp.index: return np.nan
        v=[pid(p_,q_) for c_,p_,q_ in zip(rp.columns,rp.loc[a_],rp.loc[b_]) if c_!=f and isinstance(p_,str) and isinstance(q_,str)]; return sum(p_*n for p_,n in v)/sum(n for p_,n in v) if len(v)>=4 else np.nan
    x['rp']=[r5(p_,q_) for p_,q_ in zip(x.q_asm,x.s_asm)]; CT[f]=x; y=x.dropna(subset=['rp']); y=y.assign(ex=y.id>y.rp+0)
    print(f,len(y),'median id',y.id.median(),round(y.rp.median(),1),'exceeds',round(y.ex.mean(),3),'by >10 points',round((y.id>y.rp+10).mean(),3),'other phylum',round((y.lvl=='kingdom').mean(),3),y.groupby('lvl').ex.agg(['size','sum']).T.to_dict())
print(); 
for f,x in TRB.items():
    y=x.dropna(subset=['rp']); y=y[y.q_asm.isin(hostset)]; print(f,len(y),'exceeds',round((y.id>y.rp).mean(),3),'by>10',round((y.id>y.rp+10).mean(),3),'other phylum',round((y.lvl=='kingdom').mean(),3),'other class+',round(y.lvl.isin(['kingdom','phylum']).mean(),3))
t=TRB['TIGR02436']; k=t[(t.lvl=='kingdom')&(t.id>=70)]; print(len(k)); print(k.assign(d=k.id-k.rp).sort_values('d',ascending=False)[['q_genus','q_phylum','s_genus','s_phylum','id','len','rp','d']].drop_duplicates(['q_genus','s_genus']).head(25).to_string())
k=t[t.lvl=='kingdom']; print(collections.Counter(tuple(sorted(p)) for p in zip(k.q_phylum,k.s_phylum)).most_common(20))

# ---- step 89
import pandas as pd,subprocess,gzip,os
W=STR_WORK+'/mobility'; AA=pd.read_pickle(W+'/AA.pkl'); X=AA[AA.fam2.isin(['TIGR02436','GxxExxY','DUF559'])]
r=pd.concat([d.sample(min(300,len(d)),random_state=1) for _,d in X.groupby('fam')]); os.makedirs(W+'/rps',exist_ok=True)
open(W+'/rps/q.fa','w').writelines(f'>{i}\n{s}\n' for i,s in zip(r.index,r.prot))
print(subprocess.run(f'cd {W}/cdd && rpsblast -query ../rps/q.fa -db Pfam -evalue 10 -num_threads 1 -max_target_seqs 60 -outfmt "6 qseqid sseqid evalue bitscore qstart qend sstart send slen" -out ../rps/o.tsv',shell=True,capture_output=True,text=True).stderr[-500:])
n={l.split('\t')[0]:l.split('\t')[1:3] for l in gzip.open(W+'/cdd/cddid.tbl.gz','rt')}
o=pd.read_csv(W+'/rps/o.tsv',sep='\t',header=None,names='q s ev bit qs qe ss se sl'.split()); o['pf']=[':'.join(n[x.split(':')[-1].split('|')[-1]]) for x in o.s.astype(str)]
o['fam']=r.fam.reindex(o.q).values; r.assign(prot=None).to_pickle(W+'/rps/r.pkl'); o.to_pickle(W+'/rps/o.pkl'); b=o.sort_values('ev').drop_duplicates('q')
for f,d in b.groupby('fam'): print(f,(r.fam==f).sum(),d.pf[d.ev<1e-2].value_counts().head(6).to_dict())
for f,d in o.groupby('fam'):
    d=d.sort_values('ev').drop_duplicates(['q','pf']); print(f,'share of proteins with hit E<10 / median E:',{k:(v,float('%.2g'%d.ev[d.pf==k].median())) for k,v in d.pf.value_counts().head(12).items()})

# ---- step 90
import re,numpy as np,collections,os
W=STR_WORK+'/mobility/aln/'
def fa(p):
    d={}
    for r in open(p).read().split('>')[1:]: h,s=r.split('\n',1); d[h.split()[0]]=s.replace('\n','').upper()
    return d
A20='ACDEFGHIKLMNPQRSTVWY'
for f in ['GxxExxY','DUF559','TIGR02436']:
    a=fa(W+f+'_c70.aln'); M=np.array([list(s) for s in a.values()]); n=len(M); occ=(M!='-').mean(0); K=np.where(occ>=.5)[0]
    print('\n##',f,'representatives',n,'columns with >=50% occupancy',len(K)); 
    cons=''; rows=[]
    for j,k in enumerate(K,1):
        c=collections.Counter(x for x in M[:,k] if x in A20); t=sum(c.values()); p=np.array([v/t for v in c.values()]); ic=np.log2(20)+(p*np.log2(p)).sum(); aa,v=c.most_common(1)[0]; f_=v/t; cons+=aa if f_>=.6 else aa.lower() if f_>=.35 else '.'
        de=(c['D']+c['E'])/t; rows.append((j,aa,round(f_,2),round(ic,2),round(de,2),round(c['K']/t,2),round(c['Q']/t,2)))
    print(cons); print('best columns (pos,aa,freq,bits,D+E,K,Q):'); print(sorted(sorted(rows,key=lambda r:-r[3])[:22]))
    if f=='GxxExxY':
        raw=[s.replace('-','') for s in a.values()]; m=[re.search('G..E..Y',s) for s in raw]; print('exact GxxExxY',np.mean([x is not None for x in m]),'first position',np.percentile([x.start()+1 for x in m if x],[10,50,90]),'length',np.median([len(s) for s in raw]))
        allp=fa(W+'GxxExxY.fa'); print('all proteins',len(allp),np.mean([bool(re.search('G..E..Y',s)) for s in allp.values()]))

# ---- step 91
code=r'''# copies that keep both ends of an element but not its gene: both end sequences of every element with paired arms are searched in the genome that holds it
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')
import os,sys,re,gzip,subprocess,shutil,numpy as np,pandas as pd
from multiprocessing import Pool
W=STR_WORK+'/mobility'; rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def fna(a):
    S={}
    for r in gzip.open(f'{W}/fna/{a}.fna.gz','rt').read().split('>')[1:]: h,q=r.split('\n',1); S[h.split()[0]]=re.sub('[^ACGT]','N',q.replace('\n','').upper())
    return S
def orf(s):
    m=0
    for t in (s,rc(s)):
        for k in range(3):
            c=[t[i:i+3] for i in range(k,len(t)-2,3)]; st=None
            for i,x in enumerate(c+['TAA']):
                if x in ('TAA','TAG','TGA'): 
                    if st is not None: m=max(m,3*(i-st))
                    st=None
                elif st is None and x in ('ATG','GTG','TTG'): st=i
    return m
def one(x):
    asm,d=x; T=f'{W}/tmp/nc_{asm}'; os.makedirs(T,exist_ok=True); out=[]
    try:
        S=fna(asm); open(T+'/g.fa','w').writelines(f'>{k}\n{v}\n' for k,v in S.items())
        with open(T+'/q.fa','w') as f:
            for r in d.itertuples(): f.write(f'>{r.Index}|L\n{r.seq[r.es:r.es+80]}\n>{r.Index}|R\n{r.seq[r.ee-80:r.ee]}\n')
        subprocess.run(f'cd {T}; makeblastdb -in g.fa -dbtype nucl -out g >/dev/null; blastn -task blastn -word_size 11 -query q.fa -db g -evalue 1e-4 -perc_identity 75 -dust no -max_target_seqs 5000 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore" -out o.tsv',shell=True,stderr=subprocess.DEVNULL)
        if os.path.getsize(T+'/o.tsv')==0: return out
        o=pd.read_csv(T+'/o.tsv',sep='\t',header=None,names='q s id len qs qe ss se ev bit'.split()); o['i']=o.q.str[:-2].astype(int); o['side']=o.q.str[-1]; o=o[o.len>=45]
        for (i,s),h in o.groupby(['i','s']):
            L=h[h.side=='L']; R=h[h.side=='R']; r=d.loc[i]; span=r.ee-r.es
            if len(L)==0 or len(R)==0: continue
            for l in L.itertuples():
                p=l.se>l.ss
                a0=l.ss-(l.qs-1) if p else l.ss+(l.qs-1)
                for q in R.itertuples():
                    if (q.se>q.ss)!=p: continue
                    b0=q.se+(80-q.qe) if p else q.se-(80-q.qe); n=(b0-a0+1) if p else (a0-b0+1)
                    if not 80<=n<=span+200: continue
                    lo,hi=min(a0,b0)-1,max(a0,b0); e=S[s][max(0,lo):hi]; e=e if p else rc(e)
                    out.append(dict(asm=asm,i=i,fam=r.fam2,ctg=s,lo=lo,hi=hi,p=p,n=n,span=span,lid=l.id,rid=q.id,orf=orf(e),seq=e))
    finally: shutil.rmtree(T,ignore_errors=True)
    return out
if __name__=='__main__':
    LX=pd.read_pickle(W+'/LX.pkl'); LX=LX[LX.fam2.isin(['TIGR02436','GxxExxY','DUF559'])&LX.hp&LX.intact&(LX.ee-LX.es).between(250,900)]; LX=LX[LX.pairs>=16]
    J=[(k,d[['seq','es','ee','fam2']]) for k,d in LX.groupby('asm') if os.path.exists(f'{W}/fna/{k}.fna.gz')]; out=[]
    if len(sys.argv)>2: J=J[:int(sys.argv[2])]
    del LX
    with Pool(int(sys.argv[1])) as p:
        for r in p.imap_unordered(one,J,chunksize=4): out+=r
    O=pd.DataFrame(out); O.to_pickle(W+'/noncds.pkl'); print(len(J),len(O)); 
'''
open(STR_WORK+'/mobility/s/noncds.py','w').write(code)
import subprocess,time; t=time.time()
print(subprocess.run("cd "+STR_WORK+"/mobility && python -I s/noncds.py 1 25 2>&1 | tail -5",shell=True,capture_output=True,text=True).stdout,time.time()-t)
import pandas as pd; O=pd.read_pickle(STR_WORK+'/mobility/noncds.pkl'); print(O.assign(r=O.n/O.span)[['asm','i','n','span','lid','rid','orf']].sort_values('n').head(12))

# ---- step 92
import subprocess
print(subprocess.run("cd "+STR_WORK+"/mobility && python -I s/noncds.py 1 2>&1 | tail -5",shell=True,capture_output=True,text=True).stdout)

# ---- step 93
OS=pd.read_pickle(STR_WORK+'/mobility/strain_sites.pkl').join(X_,on='i'); print(OS.groupby(['fam2','state']).size().unstack(), OS.groupby('fam2').agg(sp=('sp','nunique'),loci=('i','nunique')))
OS['ins']=OS.left_keep+(OS.b-OS.a)+OS.right_keep+np.maximum(OS.ov,0)
E1=OS[(OS.state=='empty')&(OS.lid>=.93)&(OS.rid>=.93)&(OS.llen>=100)&(OS.rlen>=100)&(OS.left_keep>=0)].copy(); print(E1.groupby('fam2').agg(pairs=('i','size'),loci=('i','nunique'),sp=('sp','nunique'),hp=('hp','mean')))
E2=E1.assign(sc=E1.lid*E1.llen+E1.rid*E1.rlen).sort_values('sc',ascending=False).drop_duplicates('i').copy(); E2['d5']=(E2.a-E2.left_keep)-E2.es; E2['d3']=(E2.b+E2.right_keep)-E2.ee
E2['cls']=np.select([E2.ov.between(2,30),E2.ov.between(-3,1),E2.ov<-3],['direct repeat','clean junction','other sequence at the empty site'],'>30')
for f,d in E2.groupby('fam2'):
    print('##',f,len(d),d.sp.nunique(),d.cls.value_counts().to_dict()); print(' ov counts',d[d.ov.between(-12,20)].ov.astype(int).value_counts().sort_index().to_dict()); d1=d[d.hp&(d.ins<1500)]; print(' n',len(d1),'ins',d1.ins.quantile([.1,.25,.5,.75,.9]).tolist(),'start vs arm',d1.d5.quantile([.1,.25,.5,.75,.9]).tolist(),'end vs arm',d1.d3.quantile([.1,.25,.5,.75,.9]).tolist(),'within 20 bp both',((d1.d5.abs()<=20)&(d1.d3.abs()<=20)).mean().round(2))
    print('  bases left at empty site', (-d.ov[d.ov<-3]).quantile([.1,.5,.9]).tolist())
z=E2[(E2.ov>=5)&(E2.ov<=30)&(E2.ins<1500)]; print(z[['fam2','sp','hp','ov','over','ins','d5','d3','pu','pd']].sort_values('sp').to_string(max_colwidth=26))

# ---- step 94
import subprocess,sys
print(subprocess.run(f"cd {STR_WORK}/mobility/af; {sys.executable} {STR_WORK}/mobility/s/cf.py --data {STR_WORK}/mobility/af --model-type alphafold2_ptm --num-models 1 --num-recycle 3 --max-msa 128:256 --recompile-padding 40 in3 out3 > log3 2>&1; tail -3 log3 | cut -c1-300",shell=True,capture_output=True,text=True).stdout)

# ---- step 95
pd.to_pickle((TRB,CT),STR_WORK+'/mobility/transfer.pkl')
y=CT['rpS13'].dropna(subset=['rp']) if 'rpS13' in CT else None
if y is not None: print('rpS13',len(y),'other phylum',(y.lvl=='kingdom').mean().round(3),'>10',(y.id>y.rp+10).mean().round(3))
R_=[]
for f,x in list(TRB.items())+list(CT.items()):
    y=x.dropna(subset=['rp']); y=y[y.q_asm.isin(hostset)&(y.lvl!='family')]; k=y[y.lvl=='kingdom']
    R_.append((f,len(y),y.q_genus.nunique(),(y.lvl=='order').mean(),(y.lvl=='kingdom').mean(),y.lvl.isin(['kingdom','phylum']).mean(),k.id.median(),k.rp.median(),(k.id>k.rp+10).mean(),(k.id-k.rp).median(),(y[y.lvl=='order'].id-y[y.lvl=='order'].rp).median()))
R_=pd.DataFrame(R_,columns='fam n genera best_same_order best_other_phylum best_other_class_or_phylum id_other_phylum rib_id_other_phylum exceeds10_other_phylum diff_other_phylum diff_same_order'.split()); print(R_.round(3).to_string())
t=TRB['TIGR02436']; k=t[(t.lvl=='kingdom')&(t.id>=70)]; print(len(k)); print(k.assign(d=k.id-k.rp).sort_values('id',ascending=False)[['q_genus','q_phylum','s_genus','s_phylum','id','len','rp','d']].drop_duplicates(['q_genus','s_genus']).head(24).to_string())
k=t[t.lvl=='kingdom']; print(collections.Counter(tuple(sorted(p)) for p in zip(k.q_phylum,k.s_phylum)).most_common(15))
for f in ('GxxExxY','DUF559'):
    t=TRB[f]; k=t[(t.lvl=='kingdom')]; print(f,collections.Counter(tuple(sorted(p)) for p in zip(k.q_phylum,k.s_phylum)).most_common(8))

# ---- step 96
am=AA.asm; fa_=AA.family; ph=AA.phylum; cl=AA['class']; od=AA.order; r2=[]
for tf in ('TIGR02436','GxxExxY','DUF559'):
    hs=set(AA[(AA.fam2==tf)].asm)
    t=TRB[tf]; t=t[t.lvl!='family']; r2.append((tf,'itself',len(t),round((t.q_order==t.s_order).mean(),3),round((t.q_phylum!=t.s_phylum).mean(),3)))
    for f in RP:
        x=pd.read_csv(f'{STR_WORK}/mobility/rpava/{f}.tsv',sep='\t',header=None,names=['q','s','id','len'],dtype={'q':'int32','s':'int32','id':'float32','len':'int16'}); ok=AA.index[(AA.fam2==f)&AA.asm.isin(hs)]; x=x[x.q.isin(ok)&x.s.isin(ok)]
        x=x[fa_.reindex(x.q).values!=fa_.reindex(x.s).values].sort_values('id',ascending=False).drop_duplicates('q')
        r2.append((tf,f,len(x),round((od.reindex(x.q).values==od.reindex(x.s).values).mean(),3),round((ph.reindex(x.q).values!=ph.reindex(x.s).values).mean(),3)))
CP=pd.DataFrame(r2,columns=['genomes_with','protein','n','best_hit_same_order','best_hit_other_phylum']); print(CP.to_string())
t=TRB['TIGR02436']; k=t[(t.lvl=='kingdom')].copy(); k['d']=k.id-k.rp
def ctglen(a,c):
    for n_,s in fna(a).items() if isinstance(fna(a),dict) else fna(a):
        if n_==c: return len(s)
top=pd.concat([TRB[f][TRB[f].lvl=='kingdom'].assign(fam=f) for f in ('TIGR02436','GxxExxY','DUF559')]); top=top[top.id>=78].sort_values('id',ascending=False).drop_duplicates(['fam','q_genus','s_genus'])
top['pk']=[tuple(sorted(p)) for p in zip(top.q,top.s)]; top=top.drop_duplicates('pk')
for r in top.itertuples():
    A,B=AA.loc[r.q],AA.loc[r.s]; la,lb=ctglen(A.asm,A.ctg),ctglen(B.asm,B.ctg)
    print(r.fam,A.genus,A.phylum,la,'|',B.genus,B.phylum,lb,'| id',r.id,'len',r.len,'rib',None if r.rp!=r.rp else round(r.rp,1),A.asm,B.asm)

# ---- step 97
for f in (evalt,prune,sub_newick,fitch,simple):
    try: print(inspect.getsource(f)[:900],'\n--')
    except Exception as e: print(e)
print(type(tb), (tb.shape if hasattr(tb,'shape') else ''), (list(tb)[:12]))
# whole elements of the closest pairs from different phyla: does similarity stop with the element?
key=lambda i: (AA.asm[i],AA.s[i])
LK={(a,s):i for i,a,s in zip(LX.index,LX.asm,LX.s)}
rows=[]
for r in top.itertuples():
    i,j=LK.get(key(r.q)),LK.get(key(r.s))
    if i is None or j is None: print('no locus',r.fam,key(r.q),key(r.s)); continue
    a,b=LX.loc[i],LX.loc[j]; A=a.seq[max(0,a.a-600):a.b+600]; B=b.seq[max(0,b.a-600):b.b+600]; z=sw(A,B); oa=min(600,a.a); ob=min(600,b.a)
    rows.append((r.fam,a.genus,b.genus,round(r.id,1),round(r.rp,1),'nt id',round(100*z[5]/z[6],1),'aln',z[6],'A start-arm/end-arm',z[1]-(oa-(a.a-a.es)) if a.hp else None,z[2]-(oa+(a.ee-a.a)) if a.hp else None,'B',z[3]-(ob-(b.a-b.es)) if b.hp else None,z[4]-(ob+(b.ee-b.a)) if b.hp else None,'CDS len',a.b-a.a))
for x in rows: print(*x)

# ---- step 98
for r in top.itertuples():
    i,j=LK.get(key(r.q)),LK.get(key(r.s)); a,b=LX.loc[i],LX.loc[j]; print(r.fam,a.genus,'|',a.gu,str(a.pu)[:40],'|',a.gd,str(a.pd)[:40],' ## ',b.genus,'|',b.gu,str(b.pu)[:40],'|',b.gd,str(b.pd)[:40])
T0=LX[LX.fam2=='TIGR02436']; 
for f in ('TIGR02436','GxxExxY','DUF559'):
    x=LX[LX.fam2==f]; pr=pd.concat([x.pu,x.pd]).astype(str); print(f,pr.str.contains('ribosomal RNA').sum(),pr[pr.str.contains('ribosomal RNA|tRNA-|ransposase|ntegrase|reverse transcriptase|formylglycine',case=False)].value_counts().head(12).to_dict())
# is a copy inside 23S rRNA?  compare 250 bp on each side with a conserved 23S gene from the same genomes
print(LX[LX.pu.astype(str).str.contains('23S ribosomal RNA$')|LX.pd.astype(str).str.contains('23S ribosomal RNA$')].groupby('fam2').agg(n=('asm','size'),genera=('genus','nunique')))
print([c for c in P.columns][:20]); print(sum(1 for _ in open(STR_WORK+'/STR_prokaryotes_data/7_Intermediate_files/x')) if 0 else '')

# ---- step 99
pat=re.compile('TTGGCTTAGAAGCAGC|GCGGCGAGCGAA|GGATAACAGGCT|GCCGTAACTATAACGGT')
for f in ('TIGR02436','GxxExxY','DUF559'):
    x=LX[LX.fam2==f]; m=[bool(pat.search(s) or pat.search(rc(s))) for s in x.seq]; y=x[m]; print(f,'copies beside 23S rRNA motifs',len(y),y.genus.nunique(),y.genus.value_counts().head(8).to_dict(),'hp',y.hp.mean() if len(y) else '')
    LX.loc[y.index,'r23']=True
def norm(p): return re.sub(r'\W+',' ',str(p).lower()).strip()
bad=re.compile('hypothetical|^nan$|duf\d+ domain|family protein$|^none$')
def shared(a,b):
    u,d=(norm(a.pu),norm(a.pd)),(norm(b.pu),norm(b.pd)); return sum(x==y and not re.search('hypothetical|^nan$|^none$|^$',x) for x,y in zip(u,d))
def nshare(i,j):
    a,b=LX.loc[i],LX.loc[j]; f=lambda x,y: x==y and not re.search('hypothetical|^nan$|^none$|^$',x)
    return int(f(norm(a.pu),norm(b.pu)))+int(f(norm(a.pd),norm(b.pd)))
def sim_flank(i,j):
    # best local nucleotide similarity of 500 bp outside the gene region (from 120 bp beyond the gene), each side
    a,b=LX.loc[i],LX.loc[j]; o=[]
    for A,B in ((a.seq[max(0,a.a-620):max(0,a.a-120)],b.seq[max(0,b.a-620):max(0,b.a-120)]),(a.seq[a.b+120:a.b+620],b.seq[b.b+120:b.b+620])): o.append(sw(A,B)[0] if len(A)>50 and len(B)>50 else 0)
    return o
res=[]; keep_={}
for f in ('TIGR02436','GxxExxY','DUF559'):
    t=TRB[f]; t=t[(t.lvl!='family')&t.rp.notna()].copy(); t['li']=[LK.get(key(q)) for q in t.q]; t['lj']=[LK.get(key(q)) for q in t.s]; t=t.dropna(subset=['li','lj']); t['share']=[nshare(i,j) for i,j in zip(t.li,t.lj)]; fl=[sim_flank(i,j) for i,j in zip(t.li,t.lj)]; t['fs']=[max(x) for x in fl]; t['ctx']=(t.share>0)|(t.fs>=25); keep_[f]=t
    for l,d in t.groupby('lvl'): 
        e=d[d.id>=d.rp+10]; res.append((f,l,len(d),round((d.share>0).mean(),3),round(d.ctx.mean(),3),'| element >10 points above ribosomal:',len(e),'different neighbours',int((~e.ctx).sum()),'max id',e[~e.ctx].id.max() if len(e) else None))
for r in res: print(*r)
pd.to_pickle(keep_,STR_WORK+'/mobility/transfer_ctx.pkl')
for f in ('TIGR02436','GxxExxY'):
    e=keep_[f]; e=e[(e.lvl=='kingdom')&~e.ctx].sort_values('id',ascending=False).drop_duplicates(['q_genus','s_genus']).head(14)
    print(e[['q_genus','q_phylum','s_genus','s_phylum','id','len','rp']].assign(a=[LX.pu[i][:22]+'/'+LX.pd[i][:22] if isinstance(LX.pu[i],str) and isinstance(LX.pd[i],str) else '' for i in e.li],b=[LX.pu[i][:22]+'/'+LX.pd[i][:22] if isinstance(LX.pu[i],str) and isinstance(LX.pd[i],str) else '' for i in e.lj]).to_string(index=False))

# ---- step 100
def canon(u):
    r=rc(u); return min([u[i:]+u[:i] for i in range(len(u))]+[r[i:]+r[:i] for i in range(len(r))])
def tandem(s,pmin=1,pmax=12):
    # longest perfect tandem repeat: at least three copies (2.5 for units of 7 or more) and at least 10 bp for units of 1-3, 12 bp otherwise
    best=None; n=len(s)
    for p in range(pmin,pmax+1):
        i=0
        while i<n-p:
            if s[i]==s[i+p]:
                j=i
                while j<n-p and s[j]==s[j+p]: j+=1
                L=j-i+p; c=L/p; u=s[i:i+p]
                if c>=(3 if p<7 else 2.5) and L>=(10 if p<=3 else 12) and 'N' not in u and not any(p%q==0 and u==u[:q]*(p//q) for q in range(1,p)):
                    if best is None or L>best[0]: best=(L,p,round(c,1),canon(u))
                i=j
            i+=1
    return best
rg=np.random.default_rng(5); O_=[]
for r in LX[LX.hp&LX.intact&LX.fam2.isin(['TIGR02436','GxxExxY','DUF559'])].itertuples():
    U=r.seq[r.es:r.a][:120]; V=r.seq[r.b:r.ee][-120:]
    for side,x in (('5',U),('3',V)):
        if len(x)<20: continue
        t=tandem(x); c=tandem(shuf(x)); O_.append((r.Index,r.fam2,side,len(x),(x.count('G')+x.count('C'))/len(x),t[0] if t else 0,t[1] if t else 0,t[2] if t else 0,t[3] if t else '',c is not None,r.genus,r.phylum))
TM=pd.DataFrame(O_,columns='i fam side len gc L unit copies motif shuffled genus phylum'.split()); TM['has']=TM.L>0; pd.to_pickle(TM,STR_WORK+'/mobility/arm_tandem.pkl')
print(TM.groupby('fam')[['has','shuffled','len','gc']].mean().round(3)); g=TM.groupby(['fam','i']).agg(has=('has','max'),both=('has','min'),genus=('genus','first'),phylum=('phylum','first')); print(g.groupby('fam')[['has','both']].mean().round(3),g.groupby('fam').size())
for f,d in TM[TM.has].groupby('fam'):
    print('##',f,len(d),'unit length',d.unit.value_counts(normalize=True).sort_index().round(2).to_dict()); m=d.groupby('motif').agg(arms=('i','size'),genera=('genus','nunique'),unit=('unit','first'),maxcop=('copies','max')).sort_values('genera',ascending=False).head(14); print(m.to_string())
print(g.reset_index().query('fam=="TIGR02436"').groupby('phylum').has.agg(['size','mean']).query('size>=30').round(3))
# both arms carry the same motif (canonical, i.e. complementary) : pairing by the repeats themselves
w=TM[TM.has].pivot_table(index=['fam','i'],columns='side',values='motif',aggfunc='first').dropna(); w['same']=w['5']==w['3']; print(w.groupby('fam').same.agg(['size','mean']))
# spacing between arms and gene, same-genus and different-genus relatives compared with random pairs
X=LX[LX.hp&LX.intact]; X=X.assign(d5=X.a-(X.a-0),)

# ---- step 101
try:
    print(TM[TM.has].groupby('fam').motif.nunique().to_dict(), 'motifs in one genus only', (TM[TM.has&(TM.fam=='TIGR02436')].groupby('motif').genus.nunique()==1).mean().round(3))
    cl_=pd.read_csv(STR_WORK+'/mobility/aln/TIGR02436_c70_cluster.tsv',sep='\t',header=None,names=['rep','m']); print(cl_.head(3)); 
    sp_=[]
    for f in ('TIGR02436','GxxExxY','DUF559'):
        c=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c70_cluster.tsv',sep='\t',header=None,names=['rep','m']); c['li']=[LK.get(key(i)) for i in c.m]; c=c.dropna(subset=['li']); c['li']=c.li.astype(int); x=LX.loc[c.li]; c=c.assign(genus=x.genus.values,fam_=x.family.values,hp=x.hp.values,d5=(x.a-x.es-x.lu).values if 'lu' in x else 0,e5=(x.a-x.es).values,e3=(x.ee-x.b).values,cds=(x.b-x.a).values); c=c[c.hp]
        rg=np.random.default_rng(1)
        def pairs(c,by):
            o=[]
            for k,d in c.groupby(by):
                if len(d)<2: continue
                v=d.sample(min(len(d),40),random_state=1); a=v.values.tolist(); 
                for i in range(len(a)):
                    for j in range(i+1,len(a)): o.append((c.columns.get_loc('genus'),a[i],a[j]))
            return o
        ge=c.columns.get_loc('genus'); 
        P1=[(a,b) for _,a,b in pairs(c,'rep') if a[ge]!=b[ge]]; ar=c.values.tolist(); P0=[(ar[i],ar[j]) for i,j in rg.integers(0,len(ar),(5000,2)) if ar[i][ge]!=ar[j][ge]]
        for n_,PP in (('same protein cluster, different genera',P1),('random, different genera',P0)):
            q=lambda col:[abs(a[c.columns.get_loc(col)]-b[c.columns.get_loc(col)]) for a,b in PP]; sp_.append((f,n_,len(PP),np.median(q('e5')),np.mean(np.array(q('e5'))<=10).round(2),np.median(q('e3')),np.mean(np.array(q('e3'))<=10).round(2),np.median(q('cds'))))
except Exception:
    __import__("builtins").print("cell 101 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 102
fa_t={int(r.split('\n')[0]):r.split('\n',1)[1].replace('\n','') for r in open(STR_WORK+'/mobility/aln/TIGR02436.fa').read().split('>')[1:]}
print(len(fa_t),[ (k in AA.index and AA.prot[k]==v, k in LX.index and LX.prot[k]==v) for k,v in list(fa_t.items())[:6]], np.mean([k in LX.index and LX.prot[k]==v for k,v in fa_t.items()]))
print({f:len(open(f'{STR_WORK}/mobility/aln/{f}.fa').read().split('>'))-1 for f in ('TIGR02436','GxxExxY','DUF559')})

# ---- step 103
try:
    LX['c70']=None
    for f in ('TIGR02436','GxxExxY','DUF559'):
        d_={r.split('\n')[0]:r.split('\n',1)[1].replace('\n','') for r in open(f'{STR_WORK}/mobility/aln/{f}.fa').read().split('>')[1:]}; c=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c70_cluster.tsv',sep='\t',header=None,names=['rep','m'],dtype=str); mp={d_[m]:r for r,m in zip(c.rep,c.m)}
        ix=LX.index[LX.fam2==f]; LX.loc[ix,'c70']=[mp.get(p) for p in LX.prot[ix]]
    sp_=[]
    for f in ('TIGR02436','GxxExxY','DUF559'):
        c=LX[(LX.fam2==f)&LX.hp&LX.intact&LX.c70.notna()&LX.genus.notna()]; c=pd.DataFrame(dict(c70=c.c70,genus=c.genus,e5=c.a-c.es,e3=c.ee-c.b,cds=c.b-c.a)); c=c.drop_duplicates(['c70','genus']); rg=np.random.default_rng(1); P1=[]
        for k,d in c.groupby('c70'):
            a=d.iloc[:40].values.tolist(); P1+=[(a[i],a[j]) for i in range(len(a)) for j in range(i+1,len(a))]
        ar=c.values.tolist(); P0=[(ar[i],ar[j]) for i,j in rg.integers(0,len(ar),(6000,2)) if ar[i][1]!=ar[j][1] and ar[i][0]!=ar[j][0]]
        for n_,PP in (('related (70% protein cluster), different genera',P1),('unrelated, different genera',P0)):
            q=lambda k:np.array([abs(a[k]-b[k]) for a,b in PP]); sp_.append((f,n_,len(PP),np.median(q(2)),(q(2)<=10).mean().round(2),np.median(q(3)),(q(3)<=10).mean().round(2),np.median(q(4))))
except Exception:
    __import__("builtins").print("cell 103 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 104
print(list(fa_t.values())[0]); print(LX[LX.fam2=='TIGR02436'].prot.iloc[0], LX.c70.notna().sum()); s_=set(LX.prot); print(np.mean([v in s_ for v in fa_t.values()]), np.mean([v+'*' in s_ for v in fa_t.values()]), np.mean([v in set(AA.prot) for v in list(fa_t.values())[:200]])); print(LX.prot.map(type).value_counts()); print(LX.st.value_counts())

# ---- step 105
for f in ('TIGR02436','GxxExxY','DUF559'):
    d_={r.split('\n')[0]:r.split('\n',1)[1].replace('\n','') for r in open(f'{STR_WORK}/mobility/aln/{f}.fa').read().split('>')[1:]}; c=pd.read_csv(f'{STR_WORK}/mobility/aln/{f}_c70_cluster.tsv',sep='\t',header=None,names=['rep','m'],dtype=str); mp={d_[m]:r for r,m in zip(c.rep,c.m)}
    ix=LX.index[LX.fam2==f]; LX.loc[ix,'c70']=[mp.get(p.rstrip('*')) for p in LX.prot[ix]]
sp_=[]
for f in ('TIGR02436','GxxExxY','DUF559'):
    c=LX[(LX.fam2==f)&LX.hp&LX.intact&LX.c70.notna()&LX.genus.notna()]; c=pd.DataFrame(dict(c70=c.c70,genus=c.genus,e5=c.a-c.es,e3=c.ee-c.b,cds=c.b-c.a)); c=c.drop_duplicates(['c70','genus']); rg=np.random.default_rng(1); P1=[]
    for k,d in c.groupby('c70'):
        a=d.iloc[:40].values.tolist(); P1+=[(a[i],a[j]) for i in range(len(a)) for j in range(i+1,len(a))]
    ar=c.values.tolist(); P0=[(ar[i],ar[j]) for i,j in rg.integers(0,len(ar),(6000,2)) if ar[i][1]!=ar[j][1] and ar[i][0]!=ar[j][0]]
    for n_,PP in (('related (70% protein cluster), different genera',P1),('unrelated, different genera',P0)):
        q=lambda k:np.array([abs(a[k]-b[k]) for a,b in PP]); sp_.append((f,n_,len(PP),np.median(q(2)),(q(2)<=10).mean().round(2),np.median(q(3)),(q(3)<=10).mean().round(2),np.median(q(4))))
SPC=pd.DataFrame(sp_,columns=['family','pairs','n','d5_median_diff','d5_within10','d3_median_diff','d3_within10','cds_median_diff']); print(SPC.to_string())
q_=LX[LX.hp&LX.intact].assign(e5=LX.a-LX.es,e3=LX.ee-LX.b,L_=LX.ee-LX.es); print(q_.groupby('fam2')[['e5','e3','L_','lu','pairs']].quantile([.1,.5,.9]).round(0).to_string())
for f in ('TIGR02436','GxxExxY','DUF559'):
    x=LX[(LX.fam2==f)&LX.intact]; print(f,len(x),'paired arms',x.hp.mean().round(3),'pairs>=16',(x.hp&(x.pairs>=16)).mean().round(3),'CDS',((x.b-x.a)).median(),'gu,gd median',x.gu.median(),x.gd.median(),'gap total',(x.gu+x.gd).median(),'same-strand both sides',((x.su==x.st)&(x.sd==x.st)).mean().round(3))
ar_=[]
for f in ('TIGR02436','GxxExxY','DUF559'):
    o=OA[f]; o=o[o.q_hp&o.s_hp&(o.q_genus!=o.s_genus)].sort_values('id',ascending=False).drop_duplicates(['q_genus','s_genus']); 
    for r in o.itertuples():
        A,B=LX.loc[r.q],LX.loc[r.s]; z0=sw(A.seq[A.a:A.b],B.seq[B.a:B.b]); z5=sw(A.seq[A.es:A.a],B.seq[B.es:B.a]); z3=sw(A.seq[A.b:A.ee],B.seq[B.b:B.ee]); ar_.append((f,r.q,r.s,100*z0[5]/max(z0[6],1),z5[0],z5[5]/max(z5[6],1),z5[6]/max(A.a-A.es,1),z3[0],z3[5]/max(z3[6],1),z3[6]/max(A.ee-A.b,1)))
ar_=pd.DataFrame(ar_,columns='f q s gene s5 i5 c5 s3 i3 c3'.split()); ar_['bin']=pd.cut(ar_.gene,[0,82,88,94,100]); print(ar_.groupby(['f','bin'],observed=True).agg(n=('q','size'),s5=('s5',lambda v:(v>=15).mean()),s3=('s3',lambda v:(v>=15).mean()),c5=('c5','median'),c3=('c3','median')).round(2))

# ---- step 106
print(OA['TIGR02436'].columns.tolist()[:40])
ar_=[]
for f in ('TIGR02436','GxxExxY','DUF559'):
    o=OA[f]; 
    if 'gene_cov' not in o: 
        o=o.assign(gene_cov=(np.minimum(o.qe,o.q_b)-np.maximum(o.qs-1,o.q_a))/(o.q_b-o.q_a))
    o=o[o.q_hp&o.s_hp&(o.q_genus!=o.s_genus)&(o.gene_cov>=.9)].sort_values('id',ascending=False).drop_duplicates(['q_genus','s_genus'])
    for r in o.itertuples():
        A,B=LX.loc[r.q],LX.loc[r.s]; z0=sw(A.seq[A.a:A.b],B.seq[B.a:B.b]); z5=sw(A.seq[A.es:A.a],B.seq[B.es:B.a]); z3=sw(A.seq[A.b:A.ee],B.seq[B.b:B.ee]); same=nshare(r.q,r.s)>0; ar_.append((f,r.q,r.s,same,100*z0[5]/max(z0[6],1),z0[6],z5[0],z5[5]/max(z5[6],1),z5[6]/max(A.a-A.es,1),z3[0],z3[5]/max(z3[6],1),z3[6]/max(A.ee-A.b,1),abs((A.a-A.es)-(B.a-B.es)),abs((A.ee-A.b)-(B.ee-B.b))))
ar_=pd.DataFrame(ar_,columns='f q s same gene gl s5 i5 c5 s3 i3 c3 dd5 dd3'.split()); ar_['bin']=pd.cut(ar_.gene,[0,82,88,100]); print(ar_.groupby(['f','same','bin'],observed=True).agg(n=('q','size'),s5=('s5',lambda v:(v>=15).mean()),s3=('s3',lambda v:(v>=15).mean()),c5=('c5','median'),c3=('c3','median'),i5=('i5','median'),dd5=('dd5','median'),dd3=('dd3','median')).round(2))
NC=pd.read_pickle(STR_WORK+'/mobility/noncds.pkl'); print(NC.shape); NC['r']=NC.n/NC.span
# keep one row per place
NC=NC[(NC.lid>=80)&(NC.rid>=80)].copy(); NC['short']=(NC.n<=.7*NC.span)&(NC.orf<200)
x=NC[NC.short].sort_values('lid',ascending=False)
def nonover(d):
    keep=[]; 
    for r in d.sort_values(['ctg','lo']).itertuples():
        if keep and keep[-1][0]==r.ctg and r.lo<keep[-1][2]-20: continue
        keep.append((r.ctg,r.lo,r.hi,r.Index))
    return [k[3] for k in keep]
idx=[i for _,d in x.groupby('asm') for i in nonover(d)]; SC=x.loc[idx].join(LX[['genus','phylum','order']],on='i'); print('places',len(SC),SC.groupby('fam').agg(n=('asm','size'),genomes=('asm','nunique'),genera=('genus','nunique'),med=('n','median')))
print(SC.groupby(['fam','genus']).agg(n=('asm','size'),genomes=('asm','nunique'),med=('n','median'),lid=('lid','median')).sort_values('n',ascending=False).head(25))

# ---- step 107
o=[]
for r in SC.itertuples():
    p=LX.loc[r.i]; e=p.seq[p.es:p.ee]; a=sw(e[:80],r.seq[:95]); b=sw(e[-80:],r.seq[-95:]); half=len(r.seq)//2
    o.append((a[5],a[6],a[2],b[5],b[6],b[1], p.a-p.es, p.ee-p.b))
SC[['ma','la','ea','mb','lb','sb','d5','d3']]=o; SC['beyond5']=SC.ea-SC.d5; SC['beyond3']=(80-SC.sb)-SC.d3
# strict: at least 60 matching bases at each end that together do not overlap within the short copy (n>=120)
SC['strict']=(SC.la>=65)&(SC.lb>=65)&(SC.n>=125); print(SC.groupby('fam').agg(all=('asm','size'),strict=('strict','sum')))
st=SC[SC.strict]; print(st.groupby('fam').agg(n=('asm','size'),genomes=('asm','nunique'),genera=('genus','nunique'),med=('n','median')))
print(st.groupby(['fam','genus','phylum']).agg(n=('asm','size'),genomes=('asm','nunique'),med=('n','median'),q1=('n',lambda v:v.quantile(.25)),q3=('n',lambda v:v.quantile(.75)),lid=('lid','median')).sort_values('n',ascending=False).groupby('fam').head(12).to_string())
# full-length copies annotated without an intact gene
for f in ('TIGR02436','GxxExxY','DUF559'): x=LX[LX.fam2==f]; print(f,'annotated copies',len(x),'broken reading frame',(~x.intact.astype(bool)).sum(), round((~x.intact.astype(bool)).mean(),3))
t=st[(st.fam=='TIGR02436')].groupby('genus').head(2); print(t[['genus','asm','i','n','span','lid','rid','orf','seq']].head(8).to_string(max_colwidth=250))
pd.to_pickle(SC,STR_WORK+'/mobility/short_copies.pkl')

# ---- step 108
print(inspect.signature(fitchk), inspect.getsource(fitchk)[:600]); print(inspect.getsource(dmat)[:400])
# complete insertions that can be aligned over gene and both arms
G5=[]
for f in ('TIGR02436','GxxExxY','DUF559'):
    o=OA[f]; o=o.assign(gene_cov=(np.minimum(o.qe,o.q_b)-np.maximum(o.qs-1,o.q_a))/(o.q_b-o.q_a)); o=o[o.q_hp&o.s_hp&(o.gene_cov>=.9)]
    par={}
    def fd(x):
        while par.setdefault(x,x)!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for r in o.itertuples():
        # the matching segment has to reach into both arms
        if r.qs-1<=r.q_a-12 and r.qe>=r.q_b+12: par[fd(r.q)]=fd(r.s)
    cm=collections.defaultdict(list)
    for x in list(par): cm[fd(x)].append(x)
    for k,v in cm.items():
        d=LX.loc[v]; G5.append((f,k,len(v),d.genus.nunique(),d.family.nunique(),d.order.nunique(),v))
G5=pd.DataFrame(G5,columns='f k n genera families orders m'.split()); print(G5[G5.genera>=4].sort_values('genera',ascending=False).drop(columns='m').head(30).to_string())
# positive control: the Cyanobacterium element ends reported from raw reads
a=[x for x in LX.asm[LX.genus.astype(str).str.contains('PCC-10605|Cyanobacterium')].unique()]; print(a, LX[LX.asm.isin(a)].groupby(['asm','fam2']).size())
L_='CTGACGTTACGCACTTATTG'; R_e='CTTTTTGCGTAACATCAG'
for g in a:
    tot=[]; 
    for n_,s in fna(g):
        for st_,t in ((1,s),(-1,rc(s))):
            ls=[m.start() for m in re.finditer('(?=C[AT]GACG?TTACGCA)',t)]; rs=[m.start()+len('TGCGTAACATCAG') for m in re.finditer('(?=TGCGTAAC[AG]TCAG)',t)]
            for x in ls:
                y=[q for q in rs if 60<q-x<900]
                if y: y=y[0]; tot.append((y-x,t[x-8:x],t[y:y+8]))
    k=[(n,l,r,max([j for j in range(3,9) if l[-j:]==r[:j]]+[0])) for n,l,r in tot]; print(g,len(k),'exact direct repeat >=6',sum(z[3]>=6 for z in k),'lengths',np.percentile([z[0] for z in k],[0,25,50,75,100]) if k else '',k[:8]); print(collections.Counter(z[1][-z[3]:] for z in k if z[3]>=6).most_common(8),'short copies',sum(z[0]<300 for z in k))

# ---- step 109
import itertools
os.makedirs(STR_WORK+'/mobility/eltree',exist_ok=True)
def trip(A,B):
    n=len(A); ok=t=0
    for i,j,k in itertools.combinations(range(n),3):
        a=[A[i,j],A[i,k],A[j,k]]; b=[B[i,j],B[i,k],B[j,k]]
        sa=sorted(a); sb=sorted(b)
        if sa[1]-sa[0]<1e-4 or sb[1]-sb[0]<1e-4: continue
        t+=1; ok+=int(np.argmin(a)==np.argmin(b))
    return ok/t if t else np.nan,t
def tree(seqs,nt,tag):
    p=f'{STR_WORK}/mobility/eltree/{tag}'; open(p+'.fa','w').writelines(f'>{k}\n{v}\n' for k,v in seqs.items())
    sh(f'mafft --quiet --auto --thread 1 {p}.fa > {p}.aln; fasttree -quiet {"-nt -gtr" if nt else "-lg"} -gamma {p}.aln > {p}.nwk 2>/dev/null'); g=ET(open(p+'.nwk').read()); g.set_outgroup(g.get_midpoint_outgroup()) if len(seqs)>2 else None; return g
E_=[]
for r in G5[(G5.genera>=4)].itertuples():
    d=LX.loc[r.m]; d=d[P.tip.reindex(d.asm).isin(ixb).values]; d=d.assign(sp_=d.asm).drop_duplicates('asm'); 
    if len(d)<5: continue
    nn=[str(i) for i in d.index]; ge=tree({str(i):s[es:ee] for i,s,es,ee in zip(d.index,d.seq,d.es,d.ee)},True,f'{r.f}_{r.k}_el'); ga=tree({str(i):s[es:a]+s[b:ee] for i,s,es,a,b,ee in zip(d.index,d.seq,d.es,d.a,d.b,d.ee)},True,f'{r.f}_{r.k}_arms'); gp=tree({str(i):s.rstrip('*') for i,s in zip(d.index,d.prot)},False,f'{r.f}_{r.k}_pr'); h=ET(sub_newick(P.tip[d.asm].values,nn))
    gr=tree({str(i):'XXXXX'.join(x for x in rp.loc[a_] if isinstance(x,str)) for i,a_ in zip(d.index,d.asm) if a_ in rp.index},False,f'{r.f}_{r.k}_rib'); 
    De,Dp,Dh,Da=[dmat(t,nn) for t in (ge,gp,h,ga)]; nr=[l.name for l in gr]; Dr=dmat(gr,nr); Dh2=dmat(ET(sub_newick(P.tip[d.asm[[int(x) for x in nr]]].values,nr)),nr); el=(d.ee-d.es)
    sites=len({(norm(a),norm(b)) for a,b in zip(d.pu,d.pd)})
    E_.append((r.f,r.k,len(nn),d.genus.nunique(),str(d['order'].iloc[0]),', '.join(sorted(set(d.genus)))[:70],sites,trip(De,Dp)[0],trip(De,Dh)[0],trip(Da,Dp)[0],trip(Dp,Dh)[0],trip(Dr,Dh2)[0],trip(De,Dh)[1]))
ELT=pd.DataFrame(E_,columns='fam group n genera order members neighbour_pairs element_vs_protein element_vs_host arms_vs_protein protein_vs_host ribosomal_vs_host triplets'.split()); print(ELT.round(2).to_string()); print(ELT[['element_vs_protein','element_vs_host','arms_vs_protein','protein_vs_host','ribosomal_vs_host']].agg(['mean','median']).round(3)); ELT.to_csv(STR_WORK+'/mobility/element_trees.csv',index=False)

# ---- step 110
print(ELT.iloc[:,7:12].mean().round(3).to_dict())
import glob
os.makedirs(STR_WORK+'/mobility/fs',exist_ok=True); 
M_={}
for p in glob.glob(STR_WORK+'/mobility/af/out3/*rank_001*.pdb')+[STR_WORK+'/mobility/af/done1/DUF559_6197_unrelaxed_alphafold2_ptm_model_2_seed_000.pdb']:
    M_[os.path.basename(p).split('_unrelaxed')[0]]=p
print(M_)
PT,PS=pd.read_pickle(STR_WORK+'/mobility/pdb/names.pkl'); print(list(PT.items())[:2] if isinstance(PT,dict) else type(PT)); print(os.listdir(STR_WORK+'/mobility/pdb')[:12])
def fseek(k):
    o=f'{STR_WORK}/mobility/fs/{k}.tsv'; sh(f'cd {STR_WORK}/mobility/fs; rm -rf t_{k}; foldseek easy-search {M_[k]} {STR_WORK}/mobility/pdb/fsdb {o} t_{k} --threads 2 -e 10 -s 9.5 --max-seqs 2000 --format-output "query,target,fident,alnlen,qstart,qend,tstart,tend,evalue,bits,prob,qtmscore,ttmscore,alntmscore,lddt,qaln,taln" >/dev/null 2>&1; rm -rf t_{k}')
    d=pd.read_csv(o,sep='\t',header=None,names='q t id len qs qe ts te ev bits prob qtm ttm atm lddt qaln taln'.split()); d['title']=[PT.get(x.replace('.pdb','').lower() if x.replace('.pdb','').lower() in PT else x.replace('.pdb',''),'') if isinstance(PT,dict) else '' for x in d.t]; return d
FS={}
for k in M_: 
    FS[k]=fseek(k); print('##',k,len(FS[k])); print(FS[k].sort_values('ev').drop_duplicates('t')[['t','id','len','ev','prob','qtm','ttm','title']].head(16).to_string(max_colwidth=75))

# ---- step 111
REF={'Cas4 SSO0001 4ic1':'4ic1_A','lambda exonuclease 3syy':'3syy_A','Holliday junction resolvase 2wcz':'2wcz_A','Vsr 1vsr':'1vsr_A','I-Bth0305I homing nuclease 3r3p':'3r3p_A','DUF559 family 3hrl':'3hrl_A'}
for k,v in REF.items(): print(k,glob.glob(f'{STR_WORK}/mobility/pdb/ch/{v}*'),PT.get(v))
def seq_ca(p):
    from Bio.Data.IUPACData import protein_letters_3to1 as t3
    s='';n=[]
    for l in open(p):
        if l.startswith('ENDMDL'): break
        if l[:4]=='ATOM' and l[12:16].strip()=='CA' and l[16] in ' A': s+=t3.get(l[17:20].title(),'X'); n.append(int(l[22:26]))
    return s,n
def us(a,b):
    o=sh(f'USalign {a} {b} -outfmt 0'); 
    tm=[float(x) for x in re.findall(r'TM-score= ([\d.]+)',o)]; L=int(re.search(r'Aligned length= *(\d+)',o).group(1)); rm=float(re.search(r'RMSD= *([\d.]+)',o).group(1)); idn=float(re.search(r'n_identical/n_aligned= *([\d.]+)',o).group(1)); al_=o.split('residue pairs')[-1].split('\n'); al_=[x for x in al_ if x.strip()]; return tm,L,rm,idn,al_[1:4]
pg,pd_=M_['GxxExxY_8495'],M_['DUF559_6197']
for k in ('GxxExxY_8495','DUF559_6197'):
    s,n=seq_ca(M_[k]); print(k,s); print([ (m.start()+1,m.group()) for m in re.finditer('G..E..Y|E.K|D|EVD|Q...Y|Q',s)])
r=us(pg,pd_); print('GxxExxY vs DUF559',r)
for k,v in REF.items():
    f=glob.glob(f'{STR_WORK}/mobility/pdb/ch/{v}*')[0]
    for q in ('GxxExxY_8495','DUF559_6197'):
        r=us(M_[q],f); print('\n',q,'vs',k,'TM(norm model, norm ref)',r[0],'aligned',r[1],'rmsd',r[2],'id',r[3]); print('\n'.join(r[4]))

# ---- step 112
tc=pd.read_csv(STR_WORK+'/mobility/tree_compare.csv'); print(tc.head(3).to_string()); jt=pd.read_csv(STR_WORK+'/mobility/joint.csv'); print(jt.to_string()); pa=pd.read_csv(STR_WORK+'/mobility/patchiness_all.csv',nrows=3); print(pa)
print(T2.groupby(['fam','w'])[['o6','n6','o7','n7']].mean().round(3)); pd.to_pickle(dict(E2=E2.drop(columns=['E']),T2=T2,TM=TM,ELT=ELT,R_=R_,CP=CP,SPC=SPC,ar_=ar_,LXs=LX.drop(columns=['seq'])),STR_WORK+'/mobility/results1.pkl')
for f in ('TIGR02436','GxxExxY','DUF559'):
    d=E2[(E2.fam2==f)&E2.hp&(E2.ins<1500)]; print(f,len(d),d.sp.nunique(),((d.d5.abs()<=20)).mean().round(3),((d.d3.abs()<=20)).mean().round(3),d.d5.median(),d.d3.median())

# ---- step 114
for f,x,_ in sets: print(f,x.rp.min(),x.rp.max(),x.id.min(),x.id.max())
for f in ('TIGR02436','GxxExxY','DUF559'):
    d=E2[E2.fam2==f]; print(f,len(d),d.cls.value_counts().to_dict(),'no more than 10 bp left',(d.ov>=-10).sum())
q=(OS[OS.state!='longer'].groupby(['fam2','sp','i']).state.agg(lambda v:(v=='empty').mean())); print('loci variable within species',q.gt(0).groupby('fam2').agg(['size','sum','mean']).round(3)); p_=OS[OS.state!='longer'].groupby(['fam2','state']).size().unstack(); print(p_.div(p_.sum(1),axis=0).round(3))

# ---- step 116
# conservation profiles for figure 3
def prof(f):
    a={r.split('\n')[0]:r.split('\n',1)[1].replace('\n','').upper() for r in open(f'{STR_WORK}/mobility/aln/{f}_c70.aln').read().split('>')[1:]}; M=np.array([list(s) for s in a.values()]); K=np.where((M!='-').mean(0)>=.5)[0]; o=[]
    for k in K:
        c=collections.Counter(x for x in M[:,k] if x in 'ACDEFGHIKLMNPQRSTVWY'); t=sum(c.values()); p=np.array(list(c.values()))/t; aa_,n=c.most_common(1)[0]; o.append((aa_,n/t,np.log2(20)+(p*np.log2(p)).sum()))
    return pd.DataFrame(o,columns='aa f bits'.split()),len(M)
PR={f:prof(f) for f in ('GxxExxY','DUF559')}; 
for f in PR: x=PR[f][0]; print(f,PR[f][1],[(i+1,r.aa,round(r.f*100,1)) for i,r in x.iterrows() if r.f>=.9])

# ---- step 117
x=LX[LX.hp&LX.intact&LX.fam2.isin(fams)]; print(x[['es','ee','a','b','u0','u1','v0','v1','lu','pairs','irs']].head(3))
x=x.assign(L5=x.u1-x.u0,L3=x.v1-x.v0,e5=x.a-x.es,e3=x.ee-x.b,cds=x.b-x.a,tot=x.ee-x.es,o5=x.es-(x.a-x.gu),o3=(x.b+x.gd)-x.ee); x['s5']=x.e5-x.L5; x['s3']=x.e3-x.L3
AR=x.groupby('fam2')[['L5','s5','cds','s3','L3','tot','o5','o3','pairs']].quantile([.25,.5,.75]).round(0); print(AR.to_string()); print(x.groupby('fam2').agg(n=('asm','size'),genera=('genus','nunique'),phyla=('phylum','nunique')))
gc=lambda s:(s.count('G')+s.count('C'))/max(len(s),1)
print(x.assign(gc=[gc(s[a:b]) for s,a,b in zip(x.seq,x.a,x.b)],ga=[gc(s[es:es+int(l)]) for s,es,l in zip(x.seq,x.es,x.L5)]).groupby('fam2')[['gc','ga']].median())

# ---- step 118
try:
    T={}
    kp=pd.concat([v.assign(family=f) for f,v in keep_.items()]); kp=kp[(kp.lvl=='kingdom')&(kp.id>=kp.rp+10)].copy()
    def loc(i): r=LX.loc[int(i)]; return r.asm,r.ctg,int(r.s),int(r.e),r.pu,r.pd
    A_=[loc(i) for i in kp.li]; B_=[loc(i) for i in kp.lj]
    T['Transfers_between_phyla']=pd.DataFrame(dict(family=kp.family,genus_1=kp.q_genus,phylum_1=kp.q_phylum,genus_2=kp.s_genus,phylum_2=kp.s_phylum,protein_identity=kp.id,aligned_aa=kp.len,ribosomal_identity=kp.rp.round(1),same_neighbours=kp.ctx,assembly_1=[a[0] for a in A_],contig_1=[a[1] for a in A_],start_1=[a[2] for a in A_],end_1=[a[3] for a in A_],upstream_1=[a[4] for a in A_],downstream_1=[a[5] for a in A_],assembly_2=[a[0] for a in B_],contig_2=[a[1] for a in B_],start_2=[a[2] for a in B_],end_2=[a[3] for a in B_],upstream_2=[a[4] for a in B_],downstream_2=[a[5] for a in B_])).sort_values('protein_identity',ascending=False)
    T['Closest_relative_level']=R_.merge(CI[['protein','lo','hi']],left_on='fam',right_on='protein').drop(columns='protein').round(4)
    T['Same_genomes_control']=CP
    T['Protein_vs_host_trees']=tc.round(4)
    T['Insertion_trees']=ELT.round(4)
    e=E2[['fam2','sp','asm','strain','genus','phylum','pu','pd','hp','cls','ov','over','ins','d5','d3','lid','rid','left']].copy(); e['ctg']=LX.ctg.reindex(E2.i).values; e['start']=LX.s.reindex(E2.i).values; e['end']=LX.e.reindex(E2.i).values
except Exception:
    __import__("builtins").print("cell 118 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 119
E2['left']=[x[int(l):int(r)] if r>l else '' for x,l,r in zip(E2.E,E2.eL,E2.eR)]
q=E2[(E2.fam2=='TIGR02436')&E2.hp&E2.left.str.len().between(20,300)]; print('self pairing of remaining sequence',len(q),np.mean([selfpair(x)>=20 for x in q.left]).round(3),np.mean([selfpair(shuf(x))>=20 for x in q.left]).round(3),'tandem',np.mean([tandem(x) is not None for x in q.left]).round(3),np.mean([tandem(shuf(x)) is not None for x in q.left]).round(3))
e=E2[['fam2','sp','asm','strain','genus','phylum','pu','pd','hp','cls','ov','over','ins','d5','d3','lid','rid','left']].copy(); e['ctg']=LX.ctg.reindex(E2.i).values; e['start']=LX.s.reindex(E2.i).values; e['end']=LX.e.reindex(E2.i).values
T['Empty_sites']=e.rename(columns=dict(fam2='family',sp='species',asm='assembly_with_copy',strain='assembly_without',pu='upstream',pd='downstream',hp='paired_arms',cls='empty_site_class',ov='flank_overlap_bp',over='repeated_sequence',ins='inserted_bp',d5='start_vs_arm_bp',d3='end_vs_arm_bp',lid='left_flank_identity',rid='right_flank_identity',left='sequence_at_empty_site',ctg='contig')).assign(sequence_at_empty_site=lambda q:q.sequence_at_empty_site.str[:300]).round(3)
st_=OS[OS.state!='longer'].groupby(['fam2','sp','i']).state.agg(strains='size',without=lambda v:int((v=='empty').sum())).reset_index(); st_=st_[st_.without>0].join(LX[['asm','ctg','s','e','pu','pd']],on='i').drop(columns='i'); T['Variable_loci']=st_.rename(columns=dict(fam2='family',sp='species',asm='assembly',ctg='contig',s='start',e='end',pu='upstream',pd='downstream',without='strains_without_copy'))
T['Arm_repeats']=TM[TM.has].join(LX[['asm','ctg','s','e']],on='i').drop(columns=['i','has','shuffled']).rename(columns=dict(fam='family',side='arm',len='arm_and_spacer_bp',L='repeat_bp',asm='assembly',ctg='contig',s='gene_start',e='gene_end')).round(3)
T['Layout']=AR.reset_index().rename(columns={'fam2':'family','level_1':'quantile','L5':'arm5_bp','s5':'arm5_to_start_bp','cds':'gene_bp','s3':'stop_to_arm3_bp','L3':'arm3_bp','tot':'element_bp','o5':'upstream_gene_to_arm_bp','o3':'arm_to_downstream_gene_bp','pairs':'paired_bases'}); T['Arm_spacing']=SPC
T['Short_copies_without_gene']=SC[SC.strict][['fam','genus','phylum','asm','ctg','lo','hi','n','span','lid','rid','orf','seq']].rename(columns=dict(fam='family',asm='assembly',ctg='contig',lo='start',hi='end',n='length_bp',span='full_copy_bp',lid='identity_5_end',rid='identity_3_end',orf='longest_ORF_bp',seq='sequence'))
ts=T2.groupby(['fam','w'])[['o6','n6','o7','n7','o8','n8']].mean().reset_index(); T['Direct_repeats_at_ends']=ts.rename(columns=dict(fam='family',w='window_bp',o6='observed_6bp',n6='expected_6bp',o7='observed_7bp',n7='expected_7bp',o8='observed_8bp',n8='expected_8bp')).round(4)
T['Joint_regression']=jt.replace({'term':{'fh':'TIGR02436','gx':'GxxExxY','du':'DUF559 (endonuclease domain-containing protein)','duany':'DUF559 (either name)','fhgx':'TIGR02436 x GxxExxY','fhdu':'TIGR02436 x DUF559','gxdu':'GxxExxY x DUF559'}}).drop(columns='terms').rename(columns=dict(y='outcome',lam='pagel_lambda'))
pa=pd.read_csv(STR_WORK+'/mobility/patchiness_all.csv'); print(pa.columns.tolist(),len(pa)); print(pa[pa.family.str.contains('^four helix bundle|GxxExxY|DUF559|^endonuclease domain-containing')].to_string())
print({k:len(v) for k,v in T.items()}); print(T['Variable_loci'].groupby('family').agg(n=('species','size'),sp=('species','nunique')))
k=T['Transfers_between_phyla']; print(k.groupby(['family','same_neighbours']).size()); print(k[~k.same_neighbours].groupby('family').agg(genera=('genus_1','nunique'),mx=('protein_identity','max')))
pd.to_pickle(T,STR_WORK+'/mobility/tables.pkl')
E2h=OS[(OS.state!='longer')&(OS.fam2=='TIGR02436')]

# ---- step 120
def coords(p,ch=None):
    s,n,X,cb=[],[],[],{}
    for l in open(p):
        if l.startswith('ENDMDL'): break
        if l[:4]=='ATOM' and l[16] in ' A' and l[12:16].strip()=='CA': n.append(int(l[22:26])); X.append([float(l[30:38]),float(l[38:46]),float(l[46:54])]); s.append(l[17:20])
    return s,n,np.array(X)
def superpose(mob,ref):
    # USalign matrix that places the first structure on the second
    m=f'{STR_WORK}/mobility/fs/mat.txt'; o=sh(f'USalign {mob} {ref} -m {m}'); 
    M=[l.split() for l in open(m) if re.match(r'^\s*[012]\s',l)][:3]; M=np.array(M,float); t,R=M[:,1],M[:,2:]; al=[x for x in o.split('residue pairs')[-1].split('\n') if x.strip()][1:4]; return t,R,al
def catal(name,f):
    # positions of the conserved catalytic columns in a model, through the family alignment
    a={r.split('\n')[0]:r.split('\n',1)[1].replace('\n','').upper() for r in open(f'{STR_WORK}/mobility/aln/{f}_c70.aln').read().split('>')[1:]}; M=np.array([list(s) for s in a.values()]); K=np.where((M!='-').mean(0)>=.5)[0]
    s,n=seq_ca(M_[name]); ks=[k for k,v in a.items() if v.replace('-','')==s]
    if not ks: 
        best=max(a,key=lambda k:sw(a[k].replace('-',''),s)[0] if 0 else sum(x==y for x,y in zip(a[k].replace('-',''),s))); ks=[best]
    row=a[ks[0]]; pos=np.cumsum([c!='-' for c in row]); out={}
    for c in {'GxxExxY':(28,68,78,80,92,96),'DUF559':(25,54,65,67,71,80)}[f]: k=K[c-1]; out[c]=(row[k],int(pos[k]))
    return ks[0],out,row.replace('-','')==s
print(catal('GxxExxY_8495','GxxExxY')); print(catal('DUF559_6197','DUF559'))
def mapped(al,qpos):
    # residue of the reference opposite each model position in the structural alignment
    q=r=0; o={}
    for a_,m_,b_ in zip(al[0],al[1].ljust(len(al[0])),al[2]):
        if a_!='-': q+=1
        if b_!='-': r+=1
        if a_!='-' and q in qpos: o[q]=(a_,b_+str(r) if b_!='-' else '-',m_)
    return o
for q,f in (('GxxExxY_8495','GxxExxY'),('DUF559_6197','DUF559')):
    ct_=catal(q,f)[1]; ps_=[v[1] for v in ct_.values()]
    for k,v in REF.items():
        t,R,al=superpose(M_[q],f'{STR_WORK}/mobility/pdb/ch/{v}.pdb'); s2,n2,_=coords(f'{STR_WORK}/mobility/pdb/ch/{v}.pdb'); m=mapped(al,ps_); print(q,'|',k,'|',{p:(x[0]+str(p),(x[1][0]+str(n2[int(x[1][1:])-1])) if x[1]!='-' else '-',x[2]) for p,x in m.items()})
t,R,al=superpose(M_['GxxExxY_8495'],M_['DUF559_6197']); print(mapped(al,[v[1] for v in catal('GxxExxY_8495','GxxExxY')[1].values()]))

# ---- step 123
print(us(M_['BT0352_2rld'],STR_WORK+'/mobility/pdb/ch/2rld_A.pdb')[:4])
# how sure is the empty-site picture: loci by phylum, and patchiness percentiles printed again
print(E2[E2.fam2=='TIGR02436'].phylum.value_counts().head(6).to_dict())
e=OA['TIGR02436']; print(ar_.groupby(['f','same']).agg(n=('q','size'),s5=('s5',lambda v:(v>=15).mean()),s3=('s3',lambda v:(v>=15).mean()),mx=('gene','max')).round(2))
p=ar_[(ar_.f=='TIGR02436')&~ar_.same&(ar_.s5>=15)&(ar_.s3>=15)]; print(len(p)); print(collections.Counter(LX.phylum[p.q]))
x=T['Transfers_between_phyla']; x=x[~x.same_neighbours]; print(x.groupby('family').apply(lambda d:len({tuple(sorted(t)) for t in zip(d.genus_1,d.genus_2)})))
# null for the arms: share of unrelated pairs reaching the same score
rg=np.random.default_rng(4); y=LX[(LX.fam2=='TIGR02436')&LX.hp]; I=rg.integers(0,len(y),(800,2)); print('unrelated arms score>=15',np.mean([sw(y.seq.iloc[i][y.es.iloc[i]:y.a.iloc[i]],y.seq.iloc[j][y.es.iloc[j]:y.a.iloc[j]])[0]>=15 for i,j in I]))
print(TM[TM.has].groupby('fam').unit.agg(lambda v:v.between(5,9).mean()), g if 0 else '')
print(LX[(LX.fam2=='TIGR02436')].shape, collections.Counter(LX.phylum[LX.fam2=='TIGR02436']).most_common(4))

# ---- step 124
F3b=F3.replace("rotation=40,ha='right',rotation_mode='anchor')","rotation=40,ha='right',rotation_mode='anchor')").replace('figsize=(7.1,6.6)','figsize=(7.0,7.2)').replace("height_ratios=[1,1,1.75]","height_ratios=[1,1,2.2]")
exec(F3b)
# Shows: Two nuclease families: bar charts of conservation per alignment column for GxxExxY and DUF559, and a heatmap of structural similarity. GxxExxY models are closest to Cas4 and DUF559 models to Vsr, I-Bth0305I and a solved DUF559 protein.
# Methods:
# 1. Panels a and b: one protein per 70% identity cluster, aligned with MAFFT; columns filled in at least half of the proteins. Letters mark the conserved catalytic-type residues.
# 2. Panel c: AlphaFold2 models (one network, three recycles, alignments from our own proteins) of three members of each family, each from a different genus.
# 3. Each model was superposed on the solved structures with US-align; the TM-score is scaled by the length of the model in the row.
# 4. The solved structures are the best characterised matches from a Foldseek search of 40,836 PDB chains; the TIGR02436 protein is the unrelated control.
fig.savefig('mobility/Fig3_two_nuclease_families.png'); check_figure(fig,'mobility/Fig3_two_nuclease_families.png',final_width_in=7.2,min_pt=7); plt.close(fig)
for m in mods:
    if m not in FS: FS[m]=fseek(m)
    d=FS[m].sort_values('ev').drop_duplicates('t'); print(m,d[['t','ev','prob','title']].head(5).to_string(header=False,index=False,max_colwidth=50)); 
    f=m.split('_')[0]; print('   residues',catal(m,f)[1],catal(m,f)[2])
T['Structure_matches']=pd.concat([FS[m].sort_values('ev').drop_duplicates('t').head(25)[['q','t','title','id','len','ev','prob','qtm','ttm','lddt']] for m in mods+['BT0352_2rld']]).rename(columns=dict(q='model',t='pdb_chain',id='identity',len='aligned_aa',ev='evalue',prob='probability',qtm='TM_by_model',ttm='TM_by_target')); T['TM_scores']=pd.DataFrame(TMM,index=[short(m) for m in mods],columns=[c[0] for c in cols]).round(3).reset_index()
r_=[]
for m in mods:
    ct_=catal(m,m.split('_')[0])[1]; pp=[v[1] for v in ct_.values()]
    for k,v in REF.items():
        if k=='DUF559 family 3hrl' and 0: continue
        al=superpose(M_[m],f'{STR_WORK}/mobility/pdb/ch/{v}.pdb')[2]; s2,n2,_=coords(f'{STR_WORK}/mobility/pdb/ch/{v}.pdb'); mm=mapped(al,pp); r_.append({'model':short(m),'solved_structure':k,**{f'column_{c}':f'{a_}{p}:'+((mm[p][1][0]+str(n2[int(mm[p][1][1:])-1])) if p in mm and mm[p][1]!='-' else '-') for c,(a_,p) in ct_.items()}})
T['Catalytic_residues']=pd.DataFrame(r_); print(T['Catalytic_residues'].to_string())

# ---- step 125
import shutil
T['Ribosomal_and_best_hits']=None; del T['Ribosomal_and_best_hits']
desc={'Transfers_between_phyla':'Proteins whose closest relative outside their taxonomic family is in another phylum and at least 10 points more similar than the ribosomal proteins of the two hosts','Closest_relative_level':'Per family: where the closest relative lies (Fig. 1d), with 95% intervals from resampling genera','Same_genomes_control':'The same for ribosomal proteins, using only the genomes that carry each family','Protein_vs_host_trees':'Protein trees against the host tree (Fig. 1e), three draws per family','Insertion_trees':'Trees of whole insertions, arms, proteins and ribosomal proteins in 15 groups (Fig. 2c)','Empty_sites':'One relative without the copy per locus, with the ends of the insertion and what the site holds (Fig. 2a,d)','Variable_loci':'Loci present in some and absent in other strains of a species','Arm_repeats':'Tandem repeats in the arms (Fig. 2b); arm 5 = upstream, 3 = downstream','Layout':'Quartiles of arm, spacer and gene lengths (Fig. 4a)','Arm_spacing':'Difference in arm-to-gene distance between related and unrelated copies','Short_copies_without_gene':'Shorter copies that keep both ends but no gene','Direct_repeats_at_ends':'Exact direct repeats at the element ends, observed against ends of another copy in the same genus','Joint_regression':'Phylogenetic regressions with the three families (Fig. 4b)','Structure_matches':'Foldseek matches of each AlphaFold model','TM_scores':'US-align TM-scores (Fig. 3c), scaled by the model in the row','Catalytic_residues':'Conserved residues of each model and the residue opposite in solved structures; numbers count residues along the solved chain sequence, not the author numbering'}
O_=STR_WORK+'/mobility/results'; print(os.path.exists(O_)); 
with pd.ExcelWriter('mobility/Tables_insertion_mobility.xlsx',engine='openpyxl') as w:
    pd.DataFrame([(k,desc[k],len(v)) for k,v in T.items()],columns=['sheet','content','rows']).to_excel(w,sheet_name='Contents',index=False)
    for k,v in T.items(): v.to_excel(w,sheet_name=k[:31],index=False)
    from openpyxl.styles import Font
    for s in w.book.worksheets:
        s.freeze_panes='A2'
        for c in s[1]: c.font=Font(name='Arial',bold=True); s.column_dimensions[c.column_letter].width=min(40,max(12,len(str(c.value))+3))
        for row in s.iter_rows(min_row=2):
            for c in row:
                if c.data_type=='f': c.data_type='s'
    w.book['Contents'].column_dimensions['B'].width=110
print({k:len(v) for k,v in T.items()}); pd.to_pickle(T,STR_WORK+'/mobility/tables.pkl'); print(os.path.getsize('mobility/Tables_insertion_mobility.xlsx'),os.getcwd())
for m in mods: shutil.copy(M_[m],f"mobility/AlphaFold_{short(m).replace(' ','_')}.pdb")
print(os.listdir('mobility'))
