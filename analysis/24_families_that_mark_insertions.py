# All gene families: insertion between operon genes, hairpin arms, STR loci, and association with their number (Fig. 3, Supplementary Fig. 19); needs src/famloci.py, hypscreen.py, hpscreen.py and pfamscan.py
# Analysis steps in the order they were run. Paths start at the work folder named in STR_WORK.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Screen every gene family for insertion between genes that are neighbors in relatives

import os,re,pickle,glob,collections,numpy as np,pandas as pd,time
N=STR_WORK+'/.cache/ncbi'; OUT=N+'/scr'; os.makedirs(OUT,exist_ok=True); t0=time.time()
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']
famc=[c for c in Q.columns if c in('family','genus','order','phylum','class','domain')]; print(famc,Q.index[:2].tolist(),[c for c in Q.columns if 'asm' in c or 'acc' in c])
key='assembly_accession' if 'assembly_accession' in Q.columns else None
idx=Q[key] if key else Q.index.to_series()
meta=pd.DataFrame({c:Q[c].values for c in famc},index=idx.values)
bad=re.compile('hypothetical|DUF|transpos|family protein$|domain-containing|uncharacter')
pid={}; C=[]; gi=[]; names=[]
A=[a for a in meta.index if os.path.exists(f'{N}/gp/{a}.pk')]; print(len(A))
# compact per-genome arrays: contig, start, end, strand, product id
for g,a in enumerate(A):
    reg,cds,_=pickle.load(open(f'{N}/gp/{a}.pk','rb')); ci={}
    m=np.array([(ci.setdefault(c[0],len(ci)),c[1],c[2],c[3]=='+',pid.setdefault(c[4] or '',len(pid)),c[7]) for c in cds],np.int32)
    if len(m)==0: C.append(m.reshape(0,6)); continue
    C.append(m[np.lexsort((m[:,1],m[:,0]))])
    if g%2000==0: print(g,len(pid),round(time.time()-t0),flush=True)
pl=np.empty(len(pid),object)
for k,v in pid.items(): pl[v]=k
isbad=np.array([bool(bad.search(p)) or p=='' for p in pl]); M=len(pl)
pickle.dump((A,pl,meta),open(OUT+'/names.pkl','wb')); 
# triples x,p,y with both neighbors on the gene's strand (reading direction), and directed adjacent pairs
tr=[];
fams=meta.loc[A,'family'].astype(str).values; byf=collections.defaultdict(list)
for g,f in enumerate(fams): byf[f].append(g)
res=[]
for f,gs in byf.items():
    if len(gs)<6 or f in('nan','None',''): continue
    keys=[];kg=[];T=[]
    for g in gs:
        m=C[g]
        if len(m)<3: continue
        c,s,e,st,p,ps=m.T; adj=(c[1:]==c[:-1])&(st[1:]==st[:-1]); x=np.where(st[:-1]==1,p[:-1],p[1:]).astype(np.int64); y=np.where(st[:-1]==1,p[1:],p[:-1]).astype(np.int64)
        k=(x*M+y)[adj]; k=np.unique(k); keys.append(k); kg.append(np.full(len(k),g))
        i=np.flatnonzero(adj[1:]&adj[:-1])+1; L=np.where(st[i]==1,p[i-1],p[i+1]).astype(np.int64); Rr=np.where(st[i]==1,p[i+1],p[i-1]).astype(np.int64)
        ok=~isbad[L]&~isbad[Rr]&(L!=Rr); i=i[ok]; T.append(np.column_stack([np.full(len(i),g),i,p[i],L[ok],Rr[ok],e[i]-s[i]+1]))
    K=np.concatenate(keys); u,cn=np.unique(K,return_counts=True); T=np.concatenate(T); q=T[:,3]*M+T[:,4]
    j=np.searchsorted(u,q); j=np.minimum(j,len(u)-1); n=np.where(u[j]==q,cn[j],0)
    # remove the genome's own copy of the pair
    own=np.concatenate([np.isin(T[T[:,0]==g][:,3]*M+T[T[:,0]==g][:,4],kk) for g,kk in zip([k[0] for k in kg],keys)]) if len(T) else np.zeros(0)
    res.append(np.column_stack([T,n-own.astype(int)]))
R=np.concatenate(res); print('triples',len(R),round(time.time()-t0)); np.save(OUT+'/triples.npy',R.astype(np.int32))
gen=pd.factorize(meta.loc[A,'genus'].astype(str))[0]
D=pd.DataFrame(dict(g=R[:,0],p=R[:,2],bp=R[:,5],ins=R[:,6]>0)); D['gen']=gen[D.g]
a=D.groupby(['p','gen']).agg(n=('ins','size'),k=('ins','sum'),bp=('bp','median')).reset_index(); a['s']=a.k/a.n
o=a.groupby('p').agg(copies=('n','sum'),ins=('k','sum'),genera=('gen','size'),ins_genera=('k',lambda x:(x>0).sum()),share_genus_mean=('s','mean'),bp=('bp','median')); o['share']=o.ins/o.copies; o['name']=pl[o.index]
o.to_pickle(OUT+'/ins.pkl'); print(o.share.describe()); z=o[(o.copies>=50)&(o.genera>=10)]; print(len(z)); print(z.sort_values('share_genus_mean',ascending=False).head(60).to_string()); print(o[o.name=='four helix bundle protein'].to_string())


# ---- Combine the insertion, neighborhood and association evidence per family
SCR=N+'/scr'; A_,pl,meta=pickle.load(open(SCR+'/names.pkl','rb')); T3=np.load(SCR+'/triples.npy'); ins=pd.read_pickle(SCR+'/ins.pkl')
gen=pd.factorize(meta.loc[A_,'genus'].astype(str))[0]; M_=len(pl)
q=T3[T3[:,6]>0]; d=pd.DataFrame(dict(p=q[:,2],ctx=q[:,3].astype(np.int64)*M_+q[:,4],gen=gen[q[:,0]])); cx=d.groupby('p').ctx.nunique(); gg_=d.groupby('p').gen.nunique(); d['n']=1; top=d.groupby(['p','ctx']).n.sum().groupby('p').max()/d.groupby('p').size()
ins['contexts']=cx.reindex(ins.index).fillna(0); ins['top_ctx']=top.reindex(ins.index); ins=ins.set_index('name')
sd=STR_WORK+'/results/ncomms/supplementary_data/'
BE=pd.read_excel(sd+'Supplementary_Data_8_genes_beside_arrays.xlsx',sheet_name='Families').set_index('name'); PN=pd.read_excel(sd+'Supplementary_Data_12_presence_absence.xlsx',sheet_name='Families_number').set_index('family'); S7=pd.read_excel(sd+'Supplementary_Data_7_gene_families.xlsx',sheet_name='Arrays').set_index('name')
F4=xl.parse('Fig4ab').set_index('name'); SW=pd.read_excel(sd+'Supplementary_Data_11_case_studies.xlsx',sheet_name='Variable_loci'); S9=xl.parse('SFig9a')
C1=ins[['copies','genera','share','share_genus_mean','bp','contexts','top_ctx']].join(BE[['obs','exp','ratio','z','orders','up','q']].add_prefix('be_'),how='outer').join(PN[['species_with_finished','effect_finished','effect_new','p_new','q','passes']].add_prefix('pn_'),how='outer').join(F4[['beta','q_gc','beta_new','p_new']].add_prefix('cn_'),how='outer')
C1.to_pickle(SCR+'/C1.pkl')
b=C1[(C1.be_q<.05)&(C1.be_ratio>1)&(C1.be_obs>=20)&(C1.be_orders>=5)].sort_values('be_ratio',ascending=False); print('beside arrays enriched',len(b)); print(b.head(60)[['be_obs','be_ratio','be_z','be_orders','share_genus_mean','contexts','genera','bp','pn_effect_finished','pn_effect_new','pn_passes']].round(2).to_string(max_colwidth=60))

# ---- List families that behave like TIGR02436 or go with array number
z=C1[(C1.genera>=15)&(C1.copies>=60)&(C1.share_genus_mean>.55)&(C1.bp<=900)].copy(); z['cpg']=z.contexts/z.genera; print(len(z)); print(z.sort_values('contexts',ascending=False).head(50)[['copies','genera','share_genus_mean','contexts','top_ctx','bp','be_obs','be_ratio','be_q','pn_effect_finished','pn_effect_new','pn_passes']].round(2).to_string(max_colwidth=60))
p=C1[C1.pn_passes==True]; print(p.sort_values('pn_effect_new')[['copies','genera','share_genus_mean','contexts','bp','be_obs','be_ratio','be_q','pn_effect_finished','pn_effect_new','cn_beta','cn_q_gc']].round(3).to_string(max_colwidth=70)); print(open(HB+'/reads.log').read()[-2500:],open(AF+'/log2').read())

# ---- Count genomes that carry each candidate family
have={os.path.basename(f)[:-7] for f in glob.glob(N+'/fna/*.fna.gz')}; AN=np.array(A_)
nm2=pd.Series(np.arange(len(pl)),index=pl)
CAND=['four helix bundle protein','GxxExxY protein','endonuclease domain-containing protein','Uma2 family endonuclease','PDDEXK nuclease domain-containing protein','virulence RhuM family protein']
for n in CAND:
    t=T3[T3[:,2]==nm2[n]]; g=set(AN[np.unique(t[:,0])]); print(n,len(t),'copies in',len(g),'genomes; sequence at hand for',len(g&have))
print(open(HB+'/reads.log').read()[-1500:],open(AF+'/log2').read()[-300:]); print(sh('ls -la '+HB+'/r '+AF)); a=sh('cat /proc/net/dev | grep eth0'); time.sleep(5); b=sh('cat /proc/net/dev | grep eth0'); print((int(b.split()[1])-int(a.split()[1]))/5e6,'MB/s')

# ---- Fetch the surroundings of the other candidate families
open(N+'/src/famloci.py','w').write(r'''# reads genomes from NCBI and keeps the surroundings of chosen gene families and of control genes
import os,sys,re,gzip,pickle,random,time,urllib.request,collections
from multiprocessing import Pool
N=sys.argv[1]; J=pickle.load(open(N+'/scr/jobs.pkl','rb')); FAM=J['fam']; OUT=N+'/scr/loci'; os.makedirs(OUT,exist_ok=True); FL=700
def dl(u):
    for a in range(6):
        try: return gzip.decompress(urllib.request.urlopen(u,timeout=90).read()).decode()
        except Exception as e: er=e; time.sleep(1.5+3*a)
    raise er
def one(x):
    asm,fp=x; f=f'{OUT}/{asm}.pkl'
    if os.path.exists(f): return 1
    try:
        l=f'{N}/fna/{asm}.fna.gz'; s=gzip.open(l,'rt').read() if os.path.exists(l) else dl(fp.replace('ftp://','https://').rstrip('/')+'/'+fp.rstrip('/').rsplit('/',1)[1]+'_genomic.fna.gz'); S={}
        for r in s.split('>')[1:]: h,q=r.split('\n',1); S[h.split(None,1)[0]]=q.replace('\n','').upper()
        cds=sorted([c for c in pickle.load(open(f'{N}/gp/{asm}.pk','rb'))[1]],key=lambda c:(c[0],c[1])); n=len(cds); out=[]; rnd=random.Random(1)
        fam=[i for i,c in enumerate(cds) if c[4] in FAM]; fs=set(fam)
        ctl=[i for i in range(1,n-1) if 300<=cds[i][2]-cds[i][1]+1<=420 and i not in fs and cds[i-1][0]==cds[i][0]==cds[i+1][0] and cds[i-1][3]==cds[i][3]==cds[i+1][3] and 'transpos' not in (cds[i][4] or '')]; ctl=rnd.sample(ctl,min(len(ctl),2*len(fam)))
        for kind,ii in (('fam',fam),('ctl',ctl)):
            for i in ii:
                c=cds[i]; q=S.get(c[0]); 
                if q is None: continue
                a=c[1]-1; e=c[2]; nb=[cds[j][:5] if 0<=j<n and cds[j][0]==c[0] else None for j in (i-1,i+1)]; lo=max(0,a-FL); out.append(dict(kind=kind,cds=c[:5]+(c[7],),nb=nb,seq=q[lo:e+FL],off=a-lo,glen=e-a))
        pickle.dump(dict(asm=asm,out=out),open(f+'.t','wb')); os.replace(f+'.t',f); return 1
    except Exception as e: return repr(e)[:90]
if __name__=='__main__':
    t0=time.time()
    with Pool(6) as p:
        for i,r in enumerate(p.imap_unordered(one,J['jobs'],chunksize=2)):
            if r!=1: print(r,flush=True)
            if i%200==0: print(i,len(J['jobs']),round(time.time()-t0),flush=True)
    print('DONE',flush=True)
''')
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']; jobs=set(); rg=np.random.default_rng(1)
for n in CAND[1:]:
    t=T3[T3[:,2]==nm2[n]]; g=pd.Series(AN[np.unique(t[:,0])]); gg2=meta.loc[g,'genus'].values
    k=g.sample(frac=1,random_state=1).groupby(pd.Series(gg2,index=g.index).astype(str)).head(3 if n=='GxxExxY protein' else 1); jobs|=set(k)
print(len(jobs)); pickle.dump(dict(fam=set(CAND),jobs=[(a,Q.ftp_path[a]) for a in sorted(jobs)]),open(SCR+'/jobs.pkl','wb'))
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/famloci.py',N],stdout=open(SCR+'/loci.log','w'),stderr=subprocess.STDOUT)
for k in ('CAMJE','MYCTU','PSEAE'): doit(k)
print(open(HB+'/reads.log').read()[-1500:],open(AF+'/log2').read()[-300:])

# ---- Fix gene names and write the unnamed-protein screen to a script
src=r'''
import os,re,gzip,pickle,glob,time,subprocess,collections,sys,numpy as np
from multiprocessing import Pool
N=sys.argv[1]; O=N+'/scr'; t0=time.time()
B='TCAG'; CT={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN')); tr=lambda s:''.join([CT.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)])
def arrays(s):
    a=np.frombuffer(s.encode(),np.uint8); out=[]
    for k in range(5,10):
        eq=np.r_[False,a[k:]==a[:-k],False]; d=np.flatnonzero(eq[1:]!=eq[:-1]); st,en=d[::2],d[1::2]; L=en-st
        for x,y in zip(st[L>=3*k],en[L>=3*k]):
            u=s[x:x+k]
            if 'N' in u or any(k%z==0 and u==u[:z]*(k//z) for z in (1,2,3,4) if z<k): continue
            out.append((int(x),int(y+k),k))
    return out
def one(x):
    f,g=x; a=os.path.basename(f)[:-7]
    if not os.path.exists(g): return a,[],[],0,0
    S={}
    for r in gzip.open(f,'rt').read().split('>')[1:]: h,q=r.split('\n',1); S[h.split()[0]]=re.sub('[^ACGT]','N',q.replace('\n','').upper())
    cds=pickle.load(open(g,'rb'))[1]; by=collections.defaultdict(list)
    for c in cds: by[c[0]].append(c)
    out=[]; na=0; ncd=len(cds)
    for sid,L in by.items():
        s=S.get(sid)
        if s is None: continue
        L.sort(key=lambda c:c[1]); st=np.array([c[1]-1 for c in L]); en=np.array([c[2] for c in L]); near=set()
        for p,q,k in arrays(s):
            j=int(np.searchsorted(st,p,'right')-1)
            if any(0<=t<len(L) and st[t]<=p and en[t]>=q for t in (j,j-1)): continue
            na+=1
            for t,d in ((j,p-en[j] if j>=0 else 1e9),(j+1,st[j+1]-q if j+1<len(L) else 1e9)):
                if 0<=t<len(L) and d<=300: near.add(t)
        for i,c in enumerate(L):
            if (c[4] or '').startswith('hypothetical') and 120<=c[2]-c[1]+1<=1500 and not c[7]:
                n=s[c[1]-1:c[2]]; p=tr(n if c[3]=='+' else rc(n)).rstrip('*')
                if '*' in p[1:]: continue
                ctx=(L[i-1][4] if i and L[i-1][3]==c[3] else '',L[i+1][4] if i+1<len(L) and L[i+1][3]==c[3] else ''); ctx=ctx if c[3]=='+' else ctx[::-1]
                out.append((f'{a}|{sid}|{c[1]}|{int(i in near)}',p,ctx))
    return a,out,na,ncd,1
if __name__=='__main__':
    F=[]; seen=set()
    for f in glob.glob(N+'/fna/*.fna.gz')+glob.glob(N+'/fna2/*.fna.gz'):
        a=os.path.basename(f)[:-7]
        if a in seen: continue
        seen.add(a); g=f'{N}/gp/{a}.pk'; F.append((f,g if os.path.exists(g) else f'{N}/gpd/{a}.pk'))
    ctx={}; ng=0; tot=0; nn=0; AR={}
    with open(O+'/hyp.faa','w') as h, Pool(2) as p:
        for a,out,na,ncd,ok in p.imap_unordered(one,F,chunksize=4):
            ng+=1; AR[a]=(na,ncd,ok)
            for n,q,c in out:
                h.write(f'>{n}\n{q}\n'); nn+=n.endswith('|1'); tot+=1
                if c[0] or c[1]: ctx[n]=c
            if ng%500==0: print(ng,tot,nn,round(time.time()-t0),flush=True)
    pickle.dump((ctx,AR),open(O+'/hypctx.pkl','wb')); print('genomes',ng,'unnamed',tot,'near',nn,flush=True)
    r=subprocess.run(f'mmseqs easy-linclust {O}/hyp.faa {O}/hc {O}/tmp --min-seq-id 0.3 -c 0.7 --cov-mode 0 --kmer-per-seq 60 --threads 2 -v 1',shell=True,capture_output=True,text=True); print(r.stdout[-500:],r.stderr[-500:],round(time.time()-t0))
'''
open(N+'/src/hypscreen.py','w').write(src)
def doit(k):
    f=glob.glob(f'{AF}/UP*_{k}_v6.pkl')
    if not f: return
    pr,rp,P=afrep.proteome(f[0],f'{AF}/g/{k}.fna'); g=gg(k); g['end3']=np.where(g.st=='+',g.e,g.s); pr['end3']=np.where(pr.st=='+',pr.hi,pr.lo-3)
    x=pr.merge(g[['c','st','end3','product','gene','locus']],on=['c','st','end3'],how='left'); rp=rp.merge(x[['acc','product','gene','locus','c','lo','hi','st']].drop_duplicates('acc'),on='acc',how='left'); rp['sp']=k; RP[k]=(x,rp); print(k,len(pr),'named',x['product'].notna().mean().round(3),rp.cls.value_counts().to_dict(),flush=True)
for k in ('HELPY','NEIG1','HAEIN','CAMJE','MYCTU','PSEAE','STAA8','METJA','MYCLE','STRR6'): doit(k)
print(open(HB+'/reads.log').read()[-1500:],open(AF+'/log2').read()[-300:],open(SCR+'/loci.log').read()[-300:])

# ---- Test the other candidate families for hairpins and arrays
_a=sys.argv; sys.argv=['x',N]; import hypscreen; sys.argv=_a
def arrs(s): return [] if len(s)<20 else hypscreen.arrays(s)
rows=[]; W=150
for f in glob.glob(SCR+'/loci/*.pkl'):
    o_=pickle.load(open(f,'rb')); a=o_['asm']; g=str(meta.genus.get(a)); ph=str(meta.phylum.get(a))
    for x in o_['out']:
        c=x['cds']; 
        if c[5]: continue
        s=x['seq']; p,q=x['off'],x['off']+x['glen']; L_,R_=x['nb']; gl=c[1]-L_[2]-1 if L_ else None; gr=R_[1]-c[2]-1 if R_ else None; sl=bool(L_ and L_[3]==c[3]); sr=bool(R_ and R_[3]==c[3]); 
        if c[3]=='-': s=rc(s); p,q=len(s)-q,len(s)-p; gl,gr,sl,sr,L_,R_=gr,gl,sr,sl,R_,L_
        u,v=s[max(0,p-W):p],s[q:q+W]
        if len(u)<W or len(v)<W: continue
        sc,oo=ir(u,v); n5=n3=0
        for z0,z1,k_ in arrs(s):
            if z1<=p+3 and gl is not None and z0>=p-min(300,max(gl,0))-3: n5+=1
            elif z0>=q-3 and gr is not None and z1<=q+min(300,max(gr,0))+3: n3+=1
        rows.append((a,g,ph,x['kind'],c[4] if x['kind']=='fam' else 'control',q-p,gl,gr,sl,sr,sc,oo[4],n5,n3,L_[4] if L_ else '',R_[4] if R_ else '',s,p,q))
LO=pd.DataFrame(rows,columns='asm genus ph kind name bp gu gd su sd sc pairs n5 n3 pu pd_ seq a b'.split()); LO['hp']=LO.sc>=30; LO['ar']=(LO.n5+LO.n3)>0; LO.to_pickle(SCR+'/LO.pkl')
def bg(d,col,B=1000): 
    t=d.groupby('genus')[col].agg(['sum','size']).values.astype(float); rg=np.random.default_rng(0); w=rg.multinomial(len(t),np.ones(len(t))/len(t),size=B)@t; r=w[:,0]/w[:,1]; return (t[:,0].sum()/t[:,1].sum(),*np.percentile(r,[2.5,97.5]))
for n,d in LO.groupby('name'):
    print(n,len(d),d.genus.nunique(),'same strand both',(d.su&d.sd).mean().round(2),'gap up/down',np.nanmedian(d.gu.astype(float)),np.nanmedian(d.gd.astype(float)),'hairpin',np.round(bg(d,'hp'),3),'array',np.round(bg(d,'ar'),3),'bp',d.bp.median(),'ph',d.ph.value_counts().head(4).to_dict())
g=LO[LO.name=='GxxExxY protein']; print(g[['pu','pd_']].value_counts().head(12)); e_=LO[LO.name=='endonuclease domain-containing protein']; print(e_[['pu','pd_']].value_counts().head(12)); print(e_[e_.ar][['ph','genus','pu','pd_','bp','gu','gd','n5','n3']].head(15).to_string())

# ---- Screen all genes for hairpin arms to find other insertion-like elements
open(N+'/src/hpscreen.c','w').write(r'''
// score of the best pairing between the 150 bp before and after a gene (same scoring as hairpin.c, score only)
#include <string.h>
#include <stdint.h>
static int8_t P[256][256]; static int rdy=0;
static void init(){ for(int a=0;a<256;a++)for(int b=0;b<256;b++)P[a][b]=-3; P['A']['T']=P['T']['A']=P['G']['C']=P['C']['G']=2; P['G']['T']=P['T']['G']=0; rdy=1; }
void scan(const char*s,const int64_t*st,const int64_t*en,int n,int W,int16_t*out,long L){ if(!rdy)init();
  for(int g=0;g<n;g++){ long a=st[g],b=en[g]; if(a<W||b+W>L){out[g]=-1;continue;} const char*U=s+a-W,*V=s+b; int16_t H[512]; memset(H,0,sizeof(H)); int best=0;
    for(int i=0;i<W;i++){ int16_t d=0; const int8_t*p=P[(unsigned char)U[i]]; int16_t left=0; for(int j=1;j<=W;j++){ int16_t h=d+p[(unsigned char)V[W-j]]; d=H[j]; int16_t u=H[j]-5; if(u>h)h=u; u=left-5; if(u>h)h=u; if(h<0)h=0; H[j]=h; left=h; if(h>best)best=h; } }
    out[g]=best; } }
''')
print(sh(f'cd {N}/src && gcc -O3 -march=native -shared -fPIC -o hpscreen.so hpscreen.c && echo ok'))
open(N+'/src/hpscreen.py','w').write(r'''
import os,sys,gzip,pickle,glob,time,ctypes,collections,numpy as np
from multiprocessing import Pool
N=sys.argv[1]; O=N+'/scr/hp'; os.makedirs(O,exist_ok=True)
sys.path.insert(0,N+'/src'); import hypscreen
lib=ctypes.CDLL(N+'/src/hpscreen.so'); V=ctypes.c_void_p
def one(x):
    f,g=x; a=os.path.basename(f)[:-7]; o=f'{O}/{a}.pkl'
    if os.path.exists(o) or not os.path.exists(g): return 0
    S={}
    for r in gzip.open(f,'rt').read().split('>')[1:]: h,q=r.split('\n',1); S[h.split()[0]]=q.replace('\n','').upper()
    by=collections.defaultdict(list)
    for c in pickle.load(open(g,'rb'))[1]: by[c[0]].append(c)
    out=[]
    for sid,L in by.items():
        s=S.get(sid)
        if s is None: continue
        L.sort(key=lambda c:c[1]); st=np.array([c[1]-1 for c in L],np.int64); en=np.array([c[2] for c in L],np.int64); r=np.zeros(len(L),np.int16); lib.scan(ctypes.c_char_p(s.encode()),st.ctypes.data_as(V),en.ctypes.data_as(V),len(L),150,r.ctypes.data_as(V),ctypes.c_long(len(s)))
        sd=np.array([c[3]=='+' for c in L]); near=np.zeros(len(L),bool)
        for p,q,k in hypscreen.arrays(s):
            j=int(np.searchsorted(st,p,'right')-1)
            if any(0<=t<len(L) and st[t]<=p and en[t]>=q for t in (j,j-1)): continue
            for t,d in ((j,p-en[j] if j>=0 else 1e9),(j+1,st[j+1]-q if j+1<len(L) else 1e9)):
                if 0<=t<len(L) and d<=300: near[t]=1
        same=np.zeros(len(L),bool)
        if len(L)>2: same[1:-1]=(sd[1:-1]==sd[:-2])&(sd[1:-1]==sd[2:])
        for i,c in enumerate(L):
            if 120<=c[2]-c[1]+1<=1500 and not c[7] and r[i]>=0: out.append((c[4] or '',f'{a}|{sid}|{c[1]}',c[2]-c[1]+1,int(r[i]),bool(same[i]),bool(near[i]),L[i-1][4] if i else '',L[i+1][4] if i+1<len(L) else ''))
    pickle.dump(out,open(o,'wb'),4); return 1
if __name__=='__main__':
    F=[]; seen=set(); t0=time.time()
    for f in sorted(glob.glob(N+'/fna/*.fna.gz'))+sorted(glob.glob(N+'/fna2/*.fna.gz')):
        a=os.path.basename(f)[:-7]
        if a in seen: continue
        seen.add(a); g=f'{N}/gp/{a}.pk'; F.append((f,g if os.path.exists(g) else f'{N}/gpd/{a}.pk'))
    with Pool(2) as p:
        for i,r in enumerate(p.imap_unordered(one,F,chunksize=4)):
            if i%250==0: print(i,len(F),round(time.time()-t0),flush=True)
    print('DONE',flush=True)
''')
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/hpscreen.py',N],stdout=open(SCR+'/hp.log','w'),stderr=subprocess.STDOUT); time.sleep(12); print(open(SCR+'/hp.log').read(), open(HB+'/reads.log').read()[-1500:])

# ---- Assemble presence of the three families in both sets of species
from scipy import sparse,stats
import strlib as SL
TB=pickle.load(open(N+'/tables_b.pkl','rb')); FA=TB[1]; asm_=TB[0].asm.values; nmid=TB[3]; SC=pd.read_pickle(N+'/SC.pkl')
FAM3=['four helix bundle protein','GxxExxY protein','endonuclease domain-containing protein']
SL.ordlab=AL.set_index('tip')[['order','class','phylum']]; SL.ordlab=SL.ordlab[~SL.ordlab.index.duplicated()]
if not getattr(SL,'tipi',None): print([x for x in dir(SL) if not x.startswith('_')][:60])
D1=AL[AL.layer=='Finished'].copy()
for n in FAM3:
    q=FA[FA[:,1]==nmid[n]]; s_=pd.Series(1.0,index=asm_[q[:,0]]); s_=s_[~s_.index.duplicated()]; D1[n]=s_.reindex(D1.index).fillna(0)
z_=np.load(N+'/XN.npz',allow_pickle=True); idn=dict(zip(SC.name,range(len(SC)))); D2=AL[AL.layer=='Isolate draft'].copy(); D2=D2[D2.index.astype(str).isin(z_['an'])] if D2.index.astype(str).isin(z_['an']).any() else D2; print(len(D2),D2.index[:2].tolist(),z_['an'][:2])
for n in FAM3: g_=set(z_['an'][z_['r'][z_['c']==idn[n]]]); D2[n]=[float(a in g_) for a in D2.index]
print(D1[FAM3].mean(),D2[FAM3].mean()); print(pd.crosstab(D1[FAM3[0]],D1[FAM3[1]])); print(D1[FAM3].corr().round(2)); del TB,FA
print(sh('date; ps aux --sort=-%cpu | head -8 | cut -c1-150; ls -la --time-sort=yes '+HB+'/r 2>/dev/null'))

# ---- Test whether the three families go with arrays independently
s=open(N+'/src/gutreads.py').read(); open(N+'/src/gutreads2.py','w').write(s.replace("S=pd.read_pickle(HB+'/reads_samples.pkl').index.tolist()","S=pd.read_pickle(HB+'/reads_samples.pkl').index.tolist()[3:50][::-1]").replace('ThreadPoolExecutor(9)','ThreadPoolExecutor(14)').replace('range(14)','range(20)'))
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/gutreads2.py',HB,N+'/src/readscan15.so','700','4'],stdout=open(HB+'/reads2.log','w'),stderr=subprocess.STDOUT)
FT=['fh','gx','du']; out=[]
for nm_,d in (('Finished genomes',D1),('New species',D2)):
    d=d.rename(columns=dict(zip(FAM3,FT))); d=d[~d.tip.duplicated()&d.tip.isin(SL.ordlab.index)]
    r=SL.fit(d,'y_arr',tr=FT); print(nm_,r['n'],'joint fold',[(f,round(2**b,2),round(2**(b-1.96*s_),2),round(2**(b+1.96*s_),2),f'{p:.1e}') for f,b,s_,p in zip(FT,r['b'][1:] if len(r['b'])>len(r['SE']) else r['b'],r['SE'],r['P'])],len(r['b']),len(r['SE']))
    for f in FT:
        r1=SL.fit(d,'y_arr',tr=[f]); k0=0; out.append((nm_,f,'alone',r1['b'][k0],r1['SE'][k0],r1['P'][k0],r1['n']))
    for i,f in enumerate(FT): out.append((nm_,f,'joint',r['b'][i],r['SE'][i],r['P'][i],r['n']))
J3=pd.DataFrame(out,columns='set family model b se p n'.split()); J3['fold']=2**J3.b; J3['lo']=2**(J3.b-1.96*J3.se); J3['hi']=2**(J3.b+1.96*J3.se); print(J3.round(4).to_string())

# ---- Compare the insertion signs of the three families with other genes
def drawfig(code,**k): 
    ns=dict(N=N,W0=W0,HB=HB,nf=nf,plt=plt,np=np,pd=pd,getp=getp,D=D,bfac=bfac,SCR=SCR,pickle=pickle,**k); exec(code,ns); return ns['fig'],ns
def boot_genus(d,col,B=2000): 
    t=d.groupby('genus')[col].agg(['sum','size']).values.astype(float); rg=np.random.default_rng(0); w=rg.multinomial(len(t),np.ones(len(t))/len(t),size=B)@t; r=w[:,0]/w[:,1]; return (t[:,0].sum()/t[:,1].sum(),*np.percentile(r,[2.5,97.5]))
HA=[]
for n,d in LO.groupby('name'): HA.append(dict(name=n,copies=len(d),genera=d.genus.nunique(),same=(d.su&d.sd).mean(),bp=d.bp.median(),**dict(zip(('hp','hplo','hphi'),boot_genus(d,'hp'))),**dict(zip(('ar','arlo','arhi'),boot_genus(d,'ar')))))
HA=pd.DataFrame(HA).set_index('name'); d=LO[LO.name.isin(CAND)&LO.su&LO.sd]; print('same-strand neighbors only',{n:[round(float(z),3) for z in boot_genus(x,'hp')] for n,x in d.groupby('name')}); print(HA.round(3).to_string()); pickle.dump((INS,HA,J3),open(SCR+'/three.pkl','wb')); print(INS.astype(float).round(3).to_string())
for n in CAND[:3]:
    x=LO[(LO.name==n)&LO.hp]; print(n,'pairs in arms median',x.pairs.median(),'IQR',x.pairs.quantile([.25,.75]).tolist(),'operon contexts',len(set(zip(x.pu,x.pd_))))
print(sh(f'date; tail -1 {SCR}/hp.log; cat {HB}/reads.log {HB}/reads2.log | cut -c1-330; ls -t {SCR}/tmp/latest | head -3'))

# ---- Align insertions with the empty site of a relative
import collections
loc_=[a for a in A_ if os.path.exists(f'{N}/fna/{a}.fna.gz')]; gl_=meta.genus; need=collections.defaultdict(set)
C3=LO[LO.name.isin(CAND[:3])&LO.su&LO.sd]
for r in C3.itertuples(): need[r.genus].add((r.pu,r.pd_))
IDX=collections.defaultdict(list); t0=time.time()
for a in loc_:
    g=str(gl_[a]); w=need.get(g)
    if not w: continue
    cds=sorted(pickle.load(open(f'{N}/gp/{a}.pk','rb'))[1],key=lambda c:(c[0],c[1]))
    for x,y in zip(cds[:-1],cds[1:]):
        if x[0]==y[0] and x[3]==y[3]:
            k=(x[4],y[4]) if x[3]=='+' else (y[4],x[4])
            if k in w: IDX[(g,)+k].append((a,x[0],x[2],y[1],x[3]))
print(len(IDX),sum(map(len,IDX.values())),round(time.time()-t0)); FNA={}
def fna(a):
    if a not in FNA:
        if len(FNA)>60: FNA.clear()
        FNA[a]={r.split('\n',1)[0].split()[0]:r.split('\n',1)[1].replace('\n','').upper() for r in gzip.open(f'{N}/fna/{a}.fna.gz','rt').read().split('>')[1:]}
    return FNA[a]
def anchor(s,e,k=14):
    pos=collections.defaultdict(list)
    for i in range(len(e)-k+1): pos[e[i:i+k]].append(i)
    return [(i,j) for i in range(len(s)-k+1) for j in pos.get(s[i:i+k],[])]
ES=[]
for (g,pu_,pd__),d in C3.groupby(['genus','pu','pd_']):
    c=[x for x in IDX.get((g,pu_,pd__),[]) if x[0] not in set(d.asm)][:4]
    if not c: continue
    for r in d.itertuples():
        best=None; s=r.seq; p,q=r.a,r.b
        for a,sid,e1,s2,st in c:
            f=fna(a).get(sid); 
            if f is None or s2-e1>400: continue
            e=f[max(0,e1-250):s2+250]; o0=e1-max(0,e1-250); e=e if st=='+' else rc(e)
            h=anchor(s,e); L_=[(i,j) for i,j in h if i<p]; R_=[(i,j) for i,j in h if i>=q]
            # colinear: longest consistent runs next to the gene
            bl=max([(i+14,j+14) for i,j in L_],default=None); 
            if not bl or not R_: continue
            br=min([(i,j) for i,j in R_ if j>=bl[1]-12],default=None)
            if not br: continue
            nL=sum(abs((i-j)-(bl[0]-bl[1]))<=3 for i,j in L_); nR=sum(abs((i-j)-(br[0]-br[1]))<=3 for i,j in R_)
            if nL>=15 and nR>=15 and (best is None or nL+nR>best[0]): best=(nL+nR,bl[0],br[0],br[1]-bl[1],a)
        if best: 
            u=s[max(0,p-150):p]; v=s[q:q+150]; sc,oo=ir(u,v); hs=p-150+oo[0]; he=q+oo[3]; ES.append((r.name if False else d.loc[r.Index,'name'],g,pu_,pd__,best[2]-best[1],best[3],best[1]-hs,best[2]-he,r.hp,p-best[1],best[2]-q))
ES=pd.DataFrame(ES,columns='name genus pu pd_ inserted gap_empty start_minus_hp end_minus_hp hp up down'.split()); print(ES.groupby('name').agg(n=('inserted','size'),gen=('genus','nunique'),med=('inserted','median'),q1=('inserted',lambda x:x.quantile(.25)),q3=('inserted',lambda x:x.quantile(.75)),up=('up','median'),dn=('down','median')))
z=ES[ES.hp]; print(z.groupby('name').agg(n=('hp','size'),s=('start_minus_hp','median'),e=('end_minus_hp','median'),s10=('start_minus_hp',lambda x:(abs(x)<=15).mean()),e10=('end_minus_hp',lambda x:(abs(x)<=15).mean()),both=('hp',lambda x:((abs(z.loc[x.index,'start_minus_hp'])<=15)&(abs(z.loc[x.index,'end_minus_hp'])<=15)).mean()))); ES.to_pickle(SCR+'/ES.pkl'); print(round(time.time()-t0))

# ---- Find unnamed protein clusters enriched beside arrays
hc=pd.read_csv(SCR+'/hc_cluster.tsv',sep='\t',header=None,names=['rep','m'],dtype='str'); hc['near']=hc.m.str.endswith('|1'); hc['asm']=hc.m.str.split('|').str[0]; print(len(hc),hc.rep.nunique(),hc.near.sum(),hc.near.mean())
gt=pd.concat([meta.genus.astype(str),AL.loc[~AL.index.isin(meta.index),'genus'].astype(str)]); gt=gt[~gt.index.duplicated()]; go_=pd.concat([meta['order'].astype(str),AL.loc[~AL.index.isin(meta.index),'order'].astype(str)]); go_=go_[~go_.index.duplicated()]
hc['genus']=hc.asm.map(gt); hc['order']=hc.asm.map(go_); rate=hc.groupby('asm').near.mean(); hc['e']=hc.asm.map(rate)
g=hc.groupby('rep').agg(n=('m','size'),near=('near','sum'),exp=('e','sum'),genera=('genus','nunique'),orders=('order','nunique')); ng_=hc[hc.near].groupby('rep').genus.nunique(); g['near_genera']=ng_.reindex(g.index).fillna(0); g['ratio']=g.near/g.exp
k=g[(g.near_genera>=4)&(g.near>=6)].copy(); k['p']=stats.poisson.sf(k.near-1,k.exp); print(len(k)); print(k.sort_values('p').head(40).round(3).to_string()); hcg=g

# ---- Rank all gene families by hairpin arms and insertion signs
HP=[]; 
for f in glob.glob(SCR+'/hp/*.pkl'):
    for p,i,bp,sc,same,near,u_,d_ in pickle.load(open(f,'rb')): HP.append((p,i,bp,sc,same,near))
HP=pd.DataFrame(HP,columns='prod id bp sc same near'.split()); print(len(HP)); HP['hp']=HP.sc>=30; HP['asm']=HP.id.str.split('|').str[0]; HP['genus']=HP.asm.map(gt)
m_=hc.copy(); m_['id']=m_.m.str.rsplit('|',n=1).str[0]; mp_=dict(zip(m_.id,m_.rep)); hy=HP['prod'].str.startswith('hypothetical')|(HP['prod']==''); HP['fam']=HP['prod']; HP.loc[hy,'fam']='~'+HP.id[hy].map(mp_).fillna('none'); print('background hairpin share',HP.hp.mean(),'same-strand',HP[HP.same].hp.mean())
a=HP.groupby(['fam','genus']).agg(n=('hp','size'),k=('hp','sum'),nr=('near','sum')).reset_index(); a['s']=a.k/a.n
fa=a.groupby('fam').agg(copies=('n','sum'),hp=('k','sum'),genera=('genus','size'),hpg=('s','mean'),near=('nr','sum')); fa['share']=fa.hp/fa.copies; fa['bp']=HP.groupby('fam').bp.median(); fa['same']=HP.groupby('fam').same.mean()
insn=ins[~ins.index.duplicated()]; fa=fa.join(insn[['copies','genera','share','share_genus_mean','contexts']].add_prefix('i_'))
fa.to_pickle(SCR+'/fa.pkl'); z=fa[(fa.genera>=8)&(fa.copies>=20)]; print(len(z)); print(z.sort_values('hpg',ascending=False).head(60)[['copies','genera','share','hpg','bp','same','near','i_copies','i_genera','i_share','i_share_genus_mean','i_contexts']].round(2).to_string(max_colwidth=60))

# ---- Apply the layout rule to named and unnamed families
nmd=fa[~fa.index.str.startswith('~')]; r1=nmd[(nmd.genera>=8)&(nmd.i_genera>=8)&(nmd.hpg>=.2)&(nmd.i_share_genus_mean>=.75)]; print('named families tested',((nmd.genera>=8)&(nmd.i_genera>=8)&(nmd.copies>=20)).sum()); print(r1[['copies','genera','share','hpg','bp','i_copies','i_genera','i_share','i_share_genus_mean','i_contexts','near']].round(2).to_string())
r2=nmd[(nmd.genera>=8)&(nmd.i_genera>=8)&(nmd.copies>=20)&(nmd.hpg>=.2)]; print(len(r2),'with >=20% hairpins, of which transposase/IS names',r2.index.str.contains('ranspos|^IS|ntegrase').sum()); print(r2[~r2.index.str.contains('ranspos|^IS')][['copies','genera','share','hpg','i_share_genus_mean','i_contexts','bp']].round(2).to_string())
un=fa[fa.index.str.startswith('~GCF')&(fa.genera>=8)&(fa.copies>=20)]; s1=un[(un.hpg>=.2)&(un.same>=.45)]; print('unnamed tested',len(un),'with arms',(un.hpg>=.2).sum(),'same strand',len(s1)); print(s1[['copies','genera','share','hpg','bp','same','near']].round(2).to_string())
nc=hcg[(hcg.near_genera>=5)&(hcg.near>=6)].copy(); nc['p']=stats.poisson.sf(nc.near-1,nc.exp); nt=len(hcg[(hcg.n*hc.near.mean())>0.5]) ; nc=nc[nc.p<1e-4].sort_values('p'); print('near-array clusters',len(nc)); 
sel=set(x[1:] for x in s1.index)|set(nc.index)
mem=HP[HP.fam.isin({'~'+x for x in sel})][['fam','id','bp','sc','same','near','asm','genus']].copy(); mem.to_pickle(SCR+'/mem.pkl'); fa.to_pickle(SCR+'/fa.pkl'); nc.to_pickle(SCR+'/nc.pkl'); s1.to_pickle(SCR+'/s1.pkl'); print(len(sel),len(mem)); HPcnt=(len(HP),HP.asm.nunique()); del HP,hc,m_,mp_; import gc; gc.collect(); print(sh('free -g | head -2'))

# ---- Prepare sequences for domain search and neighbors of unnamed families
SEQ=pd.read_pickle(SCR+'/swhyp.pkl'); inp={'sw|'+r.species.split()[0][0]+'. '+r.species.split()[1]+'|'+r.locus:r.seq for r in SEQ.itertuples()}
want={x for x in sel}; 
with open(SCR+'/hc_rep_seq.fasta') as h:
    nm_=None
    for l in h:
        if l[0]=='>': nm_=l[1:].strip().split()[0]
        elif nm_ in want: inp['cl|'+nm_]=l.strip()
trn=afrep.tr
for n,k in zip(CAND,('fh','gx','en','uma','pdd','rhum')):
    d=LO[LO.name==n].drop_duplicates('genus').head(25)
    for i,r in enumerate(d.itertuples()): inp[f'{k}|{i}']=trn(r.seq[r.a:r.b]).rstrip('*')
print(len(inp),sum(k.startswith('cl') for k in inp)); pickle.dump(inp,open(SCR+'/annot_in.pkl','wb'))
# insertion test for the unnamed clusters: neighbors of each member adjacent in another finished genome of the same GTDB family?
mm=mem.copy(); mm['sid']=mm.id.str.split('|').str[1]; mm['st']=mm.id.str.split('|').str[2].astype(int); trip=[]
import collections
for a,d in mm.groupby('asm'):
    g=f'{N}/gp/{a}.pk'; g=g if os.path.exists(g) else f'{N}/gpd/{a}.pk'; cds=sorted(pickle.load(open(g,'rb'))[1],key=lambda c:(c[0],c[1])); ix={(c[0],c[1]):i for i,c in enumerate(cds)}
    for r in d.itertuples():
        i=ix.get((r.sid,r.st))
        if i is None or i==0 or i+1>=len(cds): continue
        L_,c,R_=cds[i-1:i+2]
        if L_[0]!=c[0] or R_[0]!=c[0] or not(L_[3]==c[3]==R_[3]): continue
        x,y_=(L_[4],R_[4]) if c[3]=='+' else (R_[4],L_[4]); trip.append((r.fam,a,x or '',y_ or ''))
trip=pd.DataFrame(trip,columns='fam asm x y'.split()); badrx=re.compile('hypothetical|DUF|transpos|family protein$|domain-containing|uncharacter'); trip['spec']=[bool(a and b and a!=b and not badrx.search(a) and not badrx.search(b)) for a,b in zip(trip.x,trip.y)]; print(len(trip),trip.spec.sum()); trip.to_pickle(SCR+'/trip.pkl')
print(sh(f'cat {HB}/reads.log {HB}/reads2.log | wc -l; tail -1 {SCR}/ing.log'))

# ---- Search Pfam domains in the uncharacterized proteins
import subprocess,sys,os,time
N=STR_WORK+'/.cache/ncbi'
for _ in range(100):
    if os.path.exists(N+'/scr/annot_in.pkl'): break
    time.sleep(1)
time.sleep(2)
r=subprocess.run([sys.executable,N+'/src/pfamscan.py',N],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True); print(r.stdout[-3000:])

# ---- Rank families that carry arrays inside the gene and store the layout table
d=IG.drop_duplicates(['prod','asm','bp','frac']).copy(); d['order']=d.order.fillna('?') if False else d['order'].fillna('?'); d['genus']=d['genus'].fillna('?')
IGd=d.groupby('prod').agg(arrays=('k','size'),genomes=('asm','nunique'),genera=('genus','nunique'),orders=('order','nunique'),k=('k',lambda x:x.mode().iloc[0]),shift=('k',lambda x:(x%3!=0).mean()),cp=('cp','median'),bp=('bp','median'),frac=('frac','median'),top_order=('order',lambda x:x.value_counts(normalize=True).iloc[0])); IGd['copies']=[TOT[p] for p in IGd.index]; IGd['per100']=100*IGd.arrays/IGd.copies
q=IGd[(IGd.genera>=8)&(IGd.orders>=4)]; print(len(q),'base per 100 genes',100*len(d)/sum(TOT.values())); print(q[q.per100>=1.2].sort_values('per100',ascending=False).head(40)[['arrays','copies','per100','genera','orders','k','shift','cp','frac','bp','top_order']].round(2).to_string(max_colwidth=70)); IGd.to_pickle(SCR+'/IGd.pkl')
pt=nmd[(nmd.genera>=8)&(nmd.i_genera>=8)&(nmd.copies>=20)][['copies','genera','share','hpg','bp','near','i_copies','i_genera','i_share','i_share_genus_mean','i_contexts']].copy(); pt['mobile']=pt.index.str.contains('ranspos|^IS|ntegrase|ecombinase'); pt.to_pickle(SCR+'/layout.pkl'); print(len(pt),pt.mobile.sum())

# ---- Read the domain annotation of the candidates
AN_=pickle.load(open(SCR+'/annot_out.pkl','rb')); 
for t in ('fh','gx','en'):
    c=collections.Counter(AN_[k][0][:3] for k in AN_ if k.startswith(t+'|')); print(t,c.most_common(4),'of',sum(k.startswith(t+'|') for k in inp))
print('clusters'); 
for k in inp:
    if k.startswith('cl|'):
        x=AN_.get(k); f='~'+k[3:]; r=fa.loc[f]; u=UI.loc[f] if f in UI.index else None; print(k[3:22],int(r.copies),int(r.genera),'hp',round(r.hpg,2),'near',int(r.near),'nc' if k[3:] in nc.index else '', round(nc.ratio[k[3:]],1) if k[3:] in nc.index else '', 'len',len(inp[k]), (tuple(u.round(2)) if u is not None else ''), [(z[0],z[1],z[2][:50]) for z in x[:2]] if x else None)
print('switched')
sq=SEQ.merge(sw[['species','locus','unit','strains_with_locus','distinct_lengths','min','max','product','difference_between_frames','share_intact']],on=['species','locus'])
for r in sq.sort_values('distinct_lengths',ascending=False).itertuples():
    k='sw|'+r.species.split()[0][0]+'. '+r.species.split()[1]+'|'+r.locus; x=AN_.get(k); s=r.seq or ''
    print(r.species.split()[0][:3]+'.',r.species.split()[1][:8],r.unit,r.distinct_lengths,f'{r.min}-{r.max}',r.strains_with_locus,round(r.share_intact,2),r.product[:32],'len',len(s),'pos',r.relpos,[(z[0],z[1],z[2][:45]) for z in x[:2]] if x else s[:45])
