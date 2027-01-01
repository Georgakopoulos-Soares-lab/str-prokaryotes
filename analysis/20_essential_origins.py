# Essential genes and curated replication origins (Supplementary Figs. 15 and 16)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.
# The first cell also downloads the DEG and DoriC files.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Start counting tract lengths in raw reads of 108 strains

open(N+'/src/readcheck.py','w').write(r'''# streams Illumina reads of case-study strains from ENA and counts repeat-tract lengths between exact flanks
import sys,os,time,pickle,ctypes,zlib,urllib.request,numpy as np,pandas as pd
from multiprocessing import Pool
N=sys.argv[1]; D=N+'/reads'; S=pd.read_pickle(D+'/sel.pkl'); C=pd.read_pickle(N+'/case/CS.pkl').set_index(['case','asm']).ftp; W=18
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
enc=lambda s:int(''.join('%d%d'%divmod('ACGT'.index(c),2) for c in s),2)
def fa(b):
    o={}
    for r in b.decode().split('>')[1:]: h,q=r.split('\n',1); o[h.split()[0]]=q.replace('\n','').upper()
    return o
def one(x):
    case,asm,run,url=x; f=f'{D}/{asm}.pk'
    if os.path.exists(f): return
    try:
        a=pickle.load(open(f"{N}/case/an_{case.replace(' ','_')}.pk",'rb')); U,L=a['U'],a['L'].set_index('key'); gi=pickle.load(open(f"{N}/case/out_{case.replace(' ','_')}.pk",'rb'))['asms'].index(asm); U=U[U.gi==gi].copy(); U['alleles']=U.key.map(L.alleles); U['sw']=U.key.map(L.switch); U=U[U.alleles.notna()]
        st=U[(U.alleles==1)]; U=pd.concat([U[U.alleles>1],st.sample(min(len(st),400),random_state=1)])
        p=C[(case,asm)].replace('ftp://','https://').rstrip('/'); g=fa(zlib.decompress(urllib.request.urlopen(p+'/'+p.split('/')[-1]+'_genomic.fna.gz',timeout=90).read(),31)); allseq='#'.join(g.values()); allrc=rc(allseq); keep=[]
        for r in U.itertuples():
            s=g.get(r.acc); 
            if s is None or r.st<W: continue
            q=s[r.st:r.st+r.ln]; l=s[r.st-W:r.st]; e=s[r.st+r.ln:r.st+r.ln+W]
            if len(e)<W or set(l+e+q)-set('ACGT'): continue
            if any(allseq.count(z)+allrc.count(z)!=1 for z in (l,e)): continue
            keep.append((r.key,r.k,r.c,r.ln,r.ins,r.alleles,r.sw,q,l,e))
        n=len(keep); A=np.array([enc(k[8]) for k in keep]+[enc(rc(k[9])) for k in keep],np.uint64); B=np.array([enc(k[9]) for k in keep]+[enc(rc(k[8])) for k in keep],np.uint64); cnt=np.zeros((2*n,201),np.int32); bs=ctypes.c_int64(0)
        lib=ctypes.CDLL(N+'/src/readscan.so'); lib.scan.restype=ctypes.c_long; V=ctypes.c_void_p; lib.init(A.ctypes.data_as(V),B.ctypes.data_as(V),2*n); G=len(allseq); z=zlib.decompressobj(31); buf=b''; got=0; t0=time.time(); nr=0
        r=urllib.request.urlopen('https://'+url.split(';')[0],timeout=60)
        while bs.value<30*G and got<1.6e8 and time.time()-t0<420:
            d=r.read(1<<20)
            if not d: break
            got+=len(d); o=z.decompress(d)
            while z.eof and z.unused_data: u=z.unused_data; z=zlib.decompressobj(31); o+=z.decompress(u)
            buf+=o; ln=buf.count(b'\n'); c=ln-ln%4
            if c<4: continue
            i=len(buf); 
            for _ in range(ln-c+1): i=buf.rfind(b'\n',0,i)
            h=buf[:i+1]; buf=buf[i+1:]; nr+=lib.scan(ctypes.c_char_p(h),ctypes.c_long(len(h)),cnt.ctypes.data_as(V),ctypes.byref(bs))
        pickle.dump(dict(case=case,asm=asm,run=run,cov=bs.value/G,reads=nr,mb=got/1e6,loci=keep,cnt=cnt[:n]+cnt[n:]),open(f+'.t','wb')); os.replace(f+'.t',f); print(case,asm,run,n,round(bs.value/G,1),round(got/1e6),round(time.time()-t0),flush=True)
    except Exception as e: print('ERR',case,asm,repr(e)[:200],flush=True)
if __name__=='__main__':
    with Pool(10) as p: p.map(one,list(zip(S.case,S.asm,S.run_accession,S.fastq_ftp)),chunksize=1)
    open(D+'/done','w').write('1')
''')
subprocess.Popen([sys.executable,N+'/src/readcheck.py',N],stdout=open(N+'/reads/log','w'),stderr=subprocess.STDOUT,start_new_session=True)
os.makedirs(N+'/db',exist_ok=True)
for u in ('https://tubic.org/deg/public/download/DEG10.aa.gz','https://tubic.org/deg/public/download/deg_annotation_p.csv.zip','https://tubic.org/deg/public/download/deg_bacteria.csv.zip','https://tubic.org/doric/static/doric_data/doric14.tar.gz?v=20261012','https://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz','https://www.mgc.ac.cn/VFs/Down/VFs.xls.gz'): subprocess.Popen(['curl','-sSfL','--retry','3','-o',N+'/db/'+u.split('/')[-1].split('?')[0],u],start_new_session=True)
time.sleep(12); print(open(N+'/reads/log').read()[-600:]); print([(f,os.path.getsize(N+'/db/'+f)) for f in os.listdir(N+'/db')])


# ---- Check the virulence download, the origin table, and match essential-gene genomes to assemblies

s=open(N+'/db/VFDB_setA_pro.fas.gz','rb').read().decode('utf8','replace'); print(re.sub(r'\s+',' ',re.sub(r'<script.*?</script>|<style.*?</style>|<[^>]+>',' ',s,flags=re.S))[:500]); print(re.findall(r'href=["\']([^"\']+)',s)[:30])
print(tf.extractfile('README.txt').read().decode()[:900]); h=tf.extractfile('DoriC14_release_20261012.csv'); l=[h.readline().decode()[:1500] for _ in range(3)]; print(l[0]); print(l[1])
import csv
z=zipfile.ZipFile(N+'/db/deg_bacteria.csv.zip'); DB=[r for r in csv.reader(io.StringIO(z.read(z.namelist()[0]).decode('latin1')),delimiter=';') if len(r)>10]
Rp0=pd.read_pickle(N+'/Rp0.pkl'); print(Rp0.columns.tolist()[:12],len(Rp0)); ac={a.split('.')[0]:x for a,x in zip(Rp0.acc,Rp0.asm)}
OK=[]
for r in DB:
    q=[ac.get(x.strip().split('.')[0]) for x in r[3].split(',')]; deg=[x for x in r if x.startswith('DEG1')]; OK.append((r[0],r[3],r[4],r[5],q[0],deg[0] if deg else '',r[10],r[11]))
OK=pd.DataFrame(OK,columns='org acc ess non asm deg method medium'.split()); print(OK.to_string())


# ---- Compare my origin positions with the curated origin database

import csv; csv.field_size_limit(10**9)
X_,S_,PS,GRW,VP,vp,BS,H2,CV=pickle.load(open(N+'/position.pkl','rb')); print(X_.columns.tolist(),len(X_),X_.ok.sum()); print(X_[X_.ok].head(2).T)
want=set(X_[X_.ok].asm); rows=[]
h=io.TextIOWrapper(tf.extractfile('DoriC14_release_20261012.csv'),encoding='utf-8-sig',newline=''); rd=csv.DictReader(h)
for r in rd:
    if r['refseq'] in want and r['genome_type'].startswith('Chrom'):
        try: o=[(x['oric_start'],x['oric_end']) for x in json.loads(r['orics'])]
        except Exception: o=[]
        rows.append((r['refseq'],r['nc'],int(r['seq_size']),r['organism'],o,r['evidence_level'],r['experiment_start'],r['experiment_end']))
DO=pd.DataFrame(rows,columns='asm nc size org orics evidence es ee'.split()); DO.to_pickle(N+'/db/doric_panel.pkl'); print(len(DO),DO.asm.nunique(),DO.evidence.value_counts().to_dict(),DO.orics.map(len).value_counts().head().to_dict())
M=X_[X_.ok].merge(DO,on='asm'); M=M[(M['size']==M.L)&(M.orics.map(len)>0)]
def dist(r): return min(min((((a+b)/2-r.ori)%r.L),((r.ori-(a+b)/2)%r.L))/r.L for a,b in r.orics)
M['dd']=[dist(r) for r in M.itertuples()]; print(len(M),'median',M.dd.median(),'within 5%',(M.dd<=.05).mean(),'within 10%',(M.dd<=.1).mean()); print(M.groupby('evidence').dd.agg(['size','median',lambda x:(x<=.05).mean()]))
print(open(N+'/reads/log').read()[-500:]); print(len(os.listdir(N+'/kegg/ko')))


# ---- See where the two origin sources disagree

m=M.sort_values('dd').groupby('asm').head(1).copy(); print(len(m),'median',round(m.dd.median(),4),{q:round((m.dd<=q).mean(),3) for q in(.02,.05,.1,.2)}); print(np.histogram(m.dd,bins=np.linspace(0,.5,11))[0])
bad=m[m.dd>.1]; print('dnaA distance from my origin: agree',m[m.dd<=.05].dna.describe()[['50%','75%']].to_dict(),'disagree',bad.dna.describe()[['25%','50%','75%']].to_dict(), 'no dnaA',bad.dna.isna().mean()); print('skew strength z: agree',m[m.dd<=.05].z.median(),'disagree',bad.z.median()); print(bad.order.value_counts().head(12).to_dict()); print(m.groupby('order').dd.agg(['size',lambda x:(x<=.05).mean()]).query('size>=30').round(2).T.to_string())
AGREE=set(m[m.dd<=.05].asm); pickle.dump((AGREE,m[['asm','dd']]),open(N+'/db/agree.pkl','wb')); print(len(AGREE))


# ---- Repeat the position and strand analysis on chromosomes where both origin sources agree

import contextlib
nb=json.load(open(STR_WORK+'/results/notebook.ipynb')); CC=[''.join(c['source']) for c in nb['cells'] if c['cell_type']=='code']
def src(i):
    s=CC[i]; s=re.sub(r"pickle\.dump\([^;\n]*\)(?=;|\n|$)","0",s); s=re.sub(r"open\(N\+'/src/pathways\.py','w'\)\.write\(r'''.*?'''\)","0",s,flags=re.S); return s
from scipy import stats,sparse
import importlib,gc
def quiet(s,tail=2500):
    b=io.StringIO()
    with contextlib.redirect_stdout(b): exec(s,globals())
    return b.getvalue()[-tail:]
os.chdir(STR_WORK+'/results')
quiet(src(272)); quiet(src(273)); print(quiet(src(275),300)); ST0=pickle.load(open(N+'/path2.pkl','rb'))
s277=src(277).replace("Xo=Xp[Xp.ok]","Xp['ok']=Xp.ok&Xp.asm.isin(AGREE); Xo=Xp[Xp.ok]"); assert s277!=src(277)
print(quiet(s277,1)); LPa=LP.copy(); quiet(src(278)); STa=ST.copy(); PAa=PA.copy()
print(len(Xo)); print(STa.round(2).to_string()); x=LPa.merge(ST0[0][['name','late_early','q']],on='name',suffixes=('','_all')); print(stats.spearmanr(x.late_early,x.late_early_all)); print(x[(x.q<.05)|(x.q_all<.05)][['name','late_early','lo','hi','q','late_early_all','q_all']].round(2).to_string())
pickle.dump((LPa,STa,PAa),open(N+'/doric_robust.pkl','wb')); print(open(N+'/reads/log').read()[-900:]); print(len(os.listdir(N+'/kegg/ko')))


# ---- Score each gene product by how often it is essential, then test repeats and strand in essential and dispensable genes

O2['sp']=O2.org.str.replace('Francisella novicida','F novicida').str.split().str[:2].str.join(' '); drop={'DEG1026','DEG1030','DEG1025','DEG1027','DEG1033','DEG1039','DEG1051','DEG1002'}
D1=O2[~O2.deg.isin(drop)].drop_duplicates('sp').drop_duplicates('asm'); os.makedirs(N+'/db/faa',exist_ok=True); PE=collections.defaultdict(lambda:[0,0]); info=[]
for r in D1.itertuples():
    f=f'{N}/db/faa/{r.asm}.faa.gz'
    if not os.path.exists(f):
        p=CGi.ftp_path.get(r.asm)
        if not isinstance(p,str): print('no path',r.org); continue
        p=p.replace('ftp://','https://').rstrip('/')
        try: open(f,'wb').write(urllib.request.urlopen(p+'/'+p.split('/')[-1]+'_protein.faa.gz',timeout=60).read()); time.sleep(.4)
        except Exception as ex: print('fail',r.org,ex); continue
    ps={}; 
    for x in gzip.open(f,'rt').read().split('>')[1:]: a,q=x.split('\n',1); ps[q.replace('\n','')]=re.sub(r'\s*\[[^\]]*\]$','',a.split(' ',1)[1]).replace('MULTISPECIES: ','')
    dg=DEGp[r.deg].values(); full=set(dg); tl={q[-40:] for q in dg if len(q)>=40}; es={s for s in ps if s in full or s[-40:] in tl}; info.append((r.org,r.deg,len(ps),len(dg),len(es)))
    pr=collections.defaultdict(bool)
    for s,n in ps.items(): pr[n]|=s in es
    if len(es)>=.7*len(dg):
        for n,e in pr.items(): PE[n][0]+=e; PE[n][1]+=1
info=pd.DataFrame(info,columns='org deg proteins listed matched'.split()); info['used']=info.matched>=.7*info.listed; print(info.to_string())
ess=np.full(len(plist),-1); 
for n,(e,k) in PE.items():
    i=pid.get(n)
    if i is None or 'hypothetical' in n or 'DUF' in n: continue
    if k>=3: ess[i]=2 if e/k>=.5 else (0 if e/k<=.1 else 1)
print('products',np.bincount(ess+1),'share of genes',[round(fc[ess==v].sum()/fc.sum(),3) for v in (-1,0,1,2)])
print(quiet(src(277),1)); quiet(src(278)); print(len(Xo))  # all 2,244 chromosomes again
print('head-on share: essential',1-gco[(gf>=0)&(ess[np.maximum(gf,0)]==2)].mean(),'dispensable',1-gco[(gf>=0)&(ess[np.maximum(gf,0)]==0)].mean())
print(open(N+'/reads/log').read()[-700:]); print(len(os.listdir(N+'/kegg/ko')))


# ---- Test repeats and the strand contrast in essential and dispensable genes

ME=sparse.csr_matrix((np.ones((ess>=0).sum()),(np.flatnonzero(ess>=0),ess[ess>=0])),shape=(nX,3)); bpE=np.asarray((BPp@ME).todense()); en_=stack(enrich(ME,bpE),['rarely essential','sometimes essential','often essential']); print(en_[['repeat','name','obs','ratio','lo','hi']].round(2).to_string())
eg=np.where(gf>=0,ess[np.maximum(gf,0)],-1); eh=np.where(hf>=0,ess[np.maximum(hf,0)],-1); rows=[]
for l in ('A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','6 or 9 bp unit','frame-shifting'):
    keepR={}
    for v,nm in ((2,'often essential'),(0,'rarely essential')):
        q=sel(l)&inG&(hco>=0)&(eh==v); o=np.zeros((K,2)); np.add.at(o,(hj[q],hco[q]),1); c=np.stack([np.bincount(gj[(gco==w)&(eg==v)],weights=gl_[(gco==w)&(eg==v)],minlength=K) for w in (False,True)],1); e=o.sum(1,keepdims=True)*c/np.maximum(c.sum(1),1)[:,None]; A,B=boot(o,e); r=A.sum(0)/B.sum(0); R=(WK@A)/(WK@B); rr=R[:,0]/R[:,1]; keepR[v]=(r[0]/r[1],rr); rows.append((l,nm,int(o.sum()),r[0]/r[1],*np.percentile(rr,[2.5,97.5])))
    d=keepR[2][1]/keepR[0][1]; rows.append((l,'ratio of the two',0,keepR[2][0]/keepR[0][0],*np.nanpercentile(d,[2.5,97.5])))
ES=pd.DataFrame(rows,columns='repeat genes n head_on_over_codirectional lo hi'.split()); print(ES.round(2).to_string())
pickle.dump((ess,PE,info,en_,ES),open(N+'/essential.pkl','wb')); print(open(N+'/reads/log').read()[-300:],len(open(N+'/reads/log').readlines())); print(len(os.listdir(N+'/kegg/ko')))

