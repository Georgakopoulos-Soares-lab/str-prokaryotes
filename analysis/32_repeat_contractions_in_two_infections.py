"""Repeat contractions in N. gonorrhoeae and P. aeruginosa (Fig. 10, Supplementary Fig. 21, Supplementary Data 16); needs src/clinscan.py and clinscan.c, and no earlier script

Original analysis cells in the order they were run. Early cells look at a part of the genomes; the groups of P. aeruginosa isolates
are final only after 'Correct the source groups'. Drawing code is in figures/figure_10.py and figures/supplementary_figure_21.py.
"""

# ---- Check which clinical genome collections are reachable
import os,sys,re,json,time,glob,pickle,shutil,subprocess,collections,urllib.request,gzip,io
import numpy as np,pandas as pd
from scipy import stats
W0=os.environ['CS_WORKDIR']; N=W0+'/.cache/ncbi'; MS=W0+'/.cache/ms'; CL=W0+'/.cache/clin'; os.makedirs(CL,exist_ok=True); OUT='/work/results/ncomms'
print(os.getcwd(),shutil.disk_usage('/').free/1e9,os.path.isdir('/tmp/all'),os.path.isdir('/tmp/repo'))
def get(u,p=None,t=60,k=2,n=None):
    for i in range(k):
        try:
            b=urllib.request.urlopen(u,timeout=t).read(n) if n else urllib.request.urlopen(u,timeout=t).read()
            if p: open(p,'wb').write(b)
            return b
        except Exception as e: err=e; time.sleep(1)
    return repr(err)[:200].encode()
for u in ('https://ftp.ncbi.nlm.nih.gov/pathogen/Results/','https://codeload.github.com/gradlab/mtrC-GWAS/tar.gz/refs/heads/master','https://codeload.github.com/gradlab/mtrC-GWAS/tar.gz/refs/heads/main','https://rest.pubmlst.org/db/pubmlst_neisseria_isolates'):
    b=get(u,n=400000); print(u,len(b),b[:200] if len(b)<1000 else re.findall(rb'href="([^"]*(?:gonorr|Neisser|Pseudom|aerug)[^"]*)"',b))

# ---- Fetch the gonorrhoea study data and list pathogen metadata
import tarfile
p=CL+'/mtrc.tar.gz'
r=urllib.request.urlopen('https://codeload.github.com/gradlab/mtrC-GWAS/tar.gz/refs/heads/master',timeout=60); tot=0
with open(p,'wb') as f:
    while True:
        b=r.read(1<<20)
        if not b or tot>8e8: break
        f.write(b); tot+=len(b)
print(tot/1e6); tf=tarfile.open(p); ms=tf.getmembers(); print([(m.name.split('/',1)[-1],m.size) for m in ms if m.isfile()][:80]); print([m.name for m in ms if m.issym() or m.islnk()][:5])
def ls(u): return re.findall(r'href="([^"?/][^"]*)"[^>]*>.*?</a>\s*([\d-]+ [\d:]+)?\s*([\d.]+[KMG]?|-)?',get(u).decode())
for o in ('Neisseria_gonorrhoeae','Pseudomonas_aeruginosa'):
    L=ls(f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{o}/'); print(o,L[-6:]); u=f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{o}/latest_snps/'; print(ls(u)); print(ls(u+'Metadata/'))

# ---- Look at the clinical fields in the pathogen metadata
for a,o,v in (('ng','Neisseria_gonorrhoeae','PDG000000032.738'),('pa','Pseudomonas_aeruginosa','PDG000000036.1875')):
    f=f'{CL}/{a}_meta.tsv'
    if not os.path.exists(f): get(f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{o}/latest_snps/Metadata/{v}.metadata.tsv',f,t=100)
MNG=pd.read_csv(CL+'/ng_meta.tsv',sep='\t',dtype=str,na_values=['NULL']); MPA=pd.read_csv(CL+'/pa_meta.tsv',sep='\t',dtype=str,na_values=['NULL'])
print(MNG.columns.tolist())
for nm,M in (('ng',MNG),('pa',MPA)):
    print(nm,M.shape,'asm',M.asm_acc.notna().sum(),'asm+source',(M.asm_acc.notna()&M.isolation_source.notna()).sum())
    M['src']=M.isolation_source.str.lower().str.strip(); print(M[M.asm_acc.notna()].src.value_counts().head(45).to_dict()); print('all',M.src.value_counts().head(15).to_dict()); print(M.host_disease.str.lower().value_counts().head(25).to_dict()); 
    if 'AST_phenotypes' in M: print('AST',M.AST_phenotypes.notna().sum())

# ---- Look at the gonorrhoea study's tables
tf=tarfile.open(CL+'/mtrc.tar.gz'); 
for m in tf.getmembers():
    if m.isfile() and not re.search(r'gwas/(results|figures|reference)|efflux-lof/results',m.name): print(m.name.split('/',1)[1],m.size)
def rd(n): return tf.extractfile([m for m in tf.getmembers() if m.name.endswith(n)][0]).read().decode(errors='ignore')
print(rd('README.md')); print(rd('efflux-lof/results/farA-global.tsv')[:700]); print(rd('efflux-lof/results/farA-global.fna')[:200])

# ---- Read repeat lengths in the gonorrhoea pump genes
ST=pd.read_csv(io.StringIO(rd('metadata/strain-table-filtered.csv')),low_memory=False); print(ST.shape); print(ST.iloc[0].to_string()); 
G3=pd.read_csv(io.StringIO(rd('Supplementary-Data-3_Global-Strain-Collection.csv')),low_memory=False); G4=pd.read_csv(io.StringIO(rd('Supplementary-Data-4_Validation-Strain-Collection.csv')),low_memory=False); print(G3.columns.tolist(),len(G3)); print(G4.columns.tolist(),len(G4))
def fna(n):
    o={}; 
    for b in rd(n).split('>')[1:]: h,_,s=b.partition('\n'); o[h.split()[0]]=s.replace('\n','').upper()
    return o
FA={g:fna(f'results/{g}-global.fna') for g in ('mtrC','farA','mtrA','mtrR','mtrD','mtrE','farB','norM','macA','macB')}; FV={g:fna(f'results/{g}-validation.fna') for g in ('mtrC','farA','mtrA','mtrR')}
print({k:len(v) for k,v in FA.items()})
def runs(seq,rx,near): m=[x for x in re.finditer(rx,seq)]; return m
ref=rd('query/mtrC-ref.fna').split('\n',1)[1].replace('\n','').upper(); print([ (m.start(),m[0]) for m in re.finditer(r'(?:GC){4,}|(?:CG){4,}',ref)]); reff=rd('query/farA-ref.fna').split('\n',1)[1].replace('\n','').upper(); print([(m.start(),m[0]) for m in re.finditer(r'T{6,}',reff)])
def allele(seqs,ref,pos,end,k=12):
    L,R=ref[pos-k:pos],ref[end:end+k]; o={}
    for i,s in seqs.items():
        a=s.find(L); b=s.find(R,a+k) if a>=0 else -1; o[i]=s[a+k:b] if a>=0 and 0<=b-a-k<60 else None
    return o
m=[m for m in re.finditer(r'(?:GC){4,}|(?:CG){4,}',ref)][0]; AC=allele(FA['mtrC'],ref,m.start(),m.end()); print(collections.Counter(AC.values()).most_common(12)); m2=[m for m in re.finditer(r'T{7,}',reff)][0]; AF=allele(FA['farA'],reff,m2.start(),m2.end()); print(collections.Counter(AF.values()).most_common(12))

# ---- Write the scanner for repeat lengths in clinical genomes
csrc=r'''
// lengths of reference repeats in an assembly, found by a unique 16-base left flank and a 10-base right flank, and a sketch of 31-mers
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static int8_t C[256]; static int init=0;
static void ini(){ memset(C,-1,256); C['A']=C['a']=0;C['C']=C['c']=1;C['G']=C['g']=2;C['T']=C['t']=3; init=1; }
static inline uint64_t mix(uint64_t x){ x^=x>>33; x*=0xff51afd7ed558ccdULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }
// seq: codes 0-3, 4 = break. tab: open addressing keys (uint32 code+1 in uint64), val locus
static void scan(const uint8_t*s,int64_t n,const uint64_t*tab,const int32_t*val,uint32_t mask,const uint8_t*unit,const uint8_t*ul,const uint8_t*rf,uint8_t*out){
  uint32_t c=0; int run=0;
  for(int64_t i=0;i<n;i++){ if(s[i]>3){run=0;continue;} c=(c<<2)|s[i]; if(++run<16)continue; uint32_t h=(uint32_t)(mix(c)>>20)&mask;
    while(tab[h]){ if(tab[h]==(uint64_t)c+1){ int l=val[h]; int k=ul[l]; const uint8_t*u=unit+9*l; int64_t j=i+1; int m=0; while(j+k<=n && !memcmp(s+j,u,k) && m<240){j+=k;m+=k;}
        if(j+10<=n){ int mm=0; for(int q=0;q<10;q++) mm+=(s[j+q]!=rf[10*l+q]); if(mm<=1){ if(out[l]==255||out[l]==254) out[l]=m; else if(out[l]!=m) out[l]=253; } else if(out[l]==255) out[l]=254; }
        break; } h=(h+1)&mask; } }
}
int64_t run(const char*fa,int64_t n,const uint64_t*tab,const int32_t*val,uint32_t mask,const uint8_t*unit,const uint8_t*ul,const uint8_t*rf,int nl,uint8_t*out,uint64_t thr,uint32_t*sk,int64_t maxsk,int64_t*bp){
  if(!init)ini(); uint8_t*s=malloc(n+2); int64_t m=0; int hdr=0; int64_t b=0;
  for(int64_t i=0;i<n;i++){ char ch=fa[i]; if(ch=='>'){hdr=1;s[m++]=4;continue;} if(ch=='\n'){hdr=0;continue;} if(hdr||ch=='\r')continue; int8_t c=C[(uint8_t)ch]; s[m++]=c<0?4:c; b++; }
  *bp=b; memset(out,255,nl); scan(s,m,tab,val,mask,unit,ul,rf,out);
  uint64_t f=0,r=0,M=(1ULL<<62)-1; int rn=0; int64_t ns=0;
  for(int64_t i=0;i<m;i++){ if(s[i]>3){rn=0;continue;} f=((f<<2)|s[i])&M; r=(r>>2)|((uint64_t)(3-s[i])<<60); if(++rn<31)continue; uint64_t h=mix(f<r?f:r); if(h<thr&&ns<maxsk) sk[ns++]=(uint32_t)(h&0xffffffffu); }
  for(int64_t i=0,j=m-1;i<=j;i++,j--){ uint8_t a=s[i],d=s[j]; s[i]=d>3?4:3-d; s[j]=a>3?4:3-a; }
  scan(s,m,tab,val,mask,unit,ul,rf,out); free(s); return ns; }
'''
open(N+'/src/clinscan.c','w').write(csrc); print(subprocess.run(f'gcc -O3 -march=native -shared -fPIC -o {N}/src/clinscan.so {N}/src/clinscan.c',shell=True,capture_output=True,text=True).stderr)
py=r'''
# stream assemblies from NCBI, read the length of every reference repeat and keep a k-mer sketch
import sys,gzip,zlib,time,pickle,threading,ctypes as ct,numpy as np,http.client,os
from concurrent.futures import ThreadPoolExecutor
CL,tag,NT,frac=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); SRC=os.path.dirname(os.path.abspath(__file__))
lib=ct.CDLL(SRC+'/clinscan.so'); lib.run.restype=ct.c_int64
L=pickle.load(open(f'{CL}/{tag}_loci.pkl','rb')); J=[l.rstrip('\n').split('\t') for l in open(f'{CL}/{tag}_jobs.tsv')]
cod={c:i for i,c in enumerate('ACGT')}; nl=len(L); mask=(1<<20)-1; tab=np.zeros(mask+1,np.uint64); val=np.zeros(mask+1,np.int32); unit=np.zeros((nl,9),np.uint8); ul=np.zeros(nl,np.uint8); rf=np.zeros((nl,10),np.uint8)
def mix(x):
    M=(1<<64)-1; x^=x>>33; x=x*0xff51afd7ed558ccd&M; x^=x>>33; x=x*0xc4ceb9fe1a85ec53&M; x^=x>>33; return x
for i,(lf,u,rfl) in enumerate(L):
    c=0
    for q in lf: c=c<<2|cod[q]
    h=(mix(c)>>20)&mask
    while tab[h]: h=(h+1)&mask
    tab[h]=c+1; val[h]=i; ul[i]=len(u); unit[i,:len(u)]=[cod[q] for q in u]; rf[i]=[cod[q] for q in rfl]
P=lambda a:a.ctypes.data_as(ct.c_void_p); thr=ct.c_uint64(int(frac*2**64)); loc=threading.local(); lock=threading.Lock(); f=f'{CL}/{tag}_scan.pkl'
D=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; bad=[]; t0=time.time(); nb=[0]
def fetch(path):
    for k in range(5):
        try:
            if getattr(loc,'c',None) is None: loc.c=http.client.HTTPSConnection('ftp.ncbi.nlm.nih.gov',timeout=60)
            loc.c.request('GET',path); r=loc.c.getresponse(); b=r.read()
            if r.status==200: return b
            err=r.status
        except Exception as e: err=repr(e)[:80]
        try: loc.c.close()
        except Exception: pass
        loc.c=None; time.sleep(1+2*k)
    raise RuntimeError(err)
if os.environ.get('https_proxy') or os.environ.get('HTTPS_PROXY'):
    import urllib.request
    def fetch(path):
        for k in range(5):
            try: return urllib.request.urlopen('https://ftp.ncbi.nlm.nih.gov'+path,timeout=60).read()
            except Exception as e: err=repr(e)[:80]; time.sleep(1+2*k)
        raise RuntimeError(err)
def one(j):
    a,path=j
    try:
        b=fetch(path); fa=zlib.decompress(b,31); out=np.zeros(nl,np.uint8); sk=np.zeros(60000,np.uint32); bp=ct.c_int64(0)
        ns=lib.run(fa,ct.c_int64(len(fa)),P(tab),P(val),ct.c_uint32(mask),P(unit),P(ul),P(rf),nl,P(out),thr,P(sk),ct.c_int64(60000),ct.byref(bp))
        with lock: D[a]=(out,np.unique(sk[:ns]),bp.value); nb[0]+=len(b)
    except Exception as e: bad.append((a,repr(e)[:80]))
def save():
    with lock: d=dict(D)
    pickle.dump(d,open(f+'.t','wb')); os.replace(f+'.t',f)
todo=[j for j in J if j[0] not in D]; last=time.time()
with ThreadPoolExecutor(NT) as ex:
    for n,q in enumerate(ex.map(one,todo),1):
        if n%200==0: print(n,len(todo),round(time.time()-t0),round(nb[0]/1e6),len(bad),flush=True)
        if time.time()-last>120: save(); last=time.time()
save(); print('DONE',len(D),len(bad),bad[:3],round(time.time()-t0),flush=True)
'''
open(N+'/src/clinscan.py','w').write(py); print({k:v for k,v in os.environ.items() if 'proxy' in k.lower()}.keys())
for a,o in (('ng','Neisseria_gonorrhoeae'),('pa','Pseudomonas_aeruginosa')):
    f=f'{CL}/{a}_asm.txt'
    if not os.path.exists(f): get(f'https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/{o}/assembly_summary.txt',f,t=100)
    print(a,os.path.getsize(f)/1e6)

# ---- Group isolates by site of infection and by patient type
def asmtab(a):
    L=open(f'{CL}/{a}_asm.txt').read().split('\n'); h=[l for l in L if l.startswith('#')][-1].lstrip('# ').split('\t'); return pd.DataFrame([l.split('\t') for l in L if l and l[0]!='#'],columns=h)
ANG=asmtab('ng'); APA=asmtab('pa')
def site(s):
    s=str(s).lower()
    if re.search(r'cervi|vagin|endocx',s): return 'cervix'
    if re.search(r'rect|anus|anal|proct|anorect',s): return 'rectum'
    if re.search(r'throat|phary|oral|tonsil',s): return 'pharynx'
    if re.search(r'ureth|uret|penis|penile',s): return 'urethra'
    if re.search(r'blood|synov|joint|csf|cerebro|dissem|knee',s): return 'invasive'
    return None
MNG['site']=MNG.isolation_source.map(site); x=MNG[MNG.asm_acc.notna()&MNG.site.notna()]; print(x.site.value_counts().to_dict()); print(pd.crosstab(x.bioproject_acc,x.site).assign(t=lambda d:d.sum(1)).sort_values('t',ascending=False).head(20).to_string()); print(MNG[MNG.site.notna()].site.value_counts().to_dict(), x.isolation_source[x.site=='cervix'].value_counts().head(12).to_dict())
t=(MPA.host_disease.fillna('')+' | '+MPA.isolation_source.fillna('')+' | '+MPA.get('project_name',pd.Series('',index=MPA.index)).fillna('')).str.lower()
non=t.str.contains(r'non[- ]?(?:cf|cystic)|without cystic|no cystic'); cf=t.str.contains(r'cystic fibrosis|\bcf\b|mucoviscid')&~non; MPA['grp']=None
MPA.loc[cf,'grp']='CF'; src_=MPA.isolation_source.fillna('').str.lower(); hd=MPA.host_disease.fillna('').str.lower()
MPA.loc[~cf&(non|hd.str.contains('bronchiectasis|copd')|src_.str.contains('bronchiectasis')),'grp']='chronic non-CF'
MPA.loc[MPA.grp.isna()&src_.str.contains(r'blood|urin|wound|\bear\b|eye|cornea|burn|abscess|tissue|pus|bile|peritone|csf|skin|catheter|bone')&~src_.str.contains('environ|sink|water'),'grp']='acute'
MPA.loc[MPA.grp.isna()&src_.str.contains(r'environ|sink|water|soil|river|plant|sewage|drain\b'),'grp']='environment'
MPA.loc[MPA.grp.isna()&src_.str.contains(r'sputum|lung|respir|bronch|trache|balf'),'grp']='respiratory, unspecified'
y=MPA[MPA.asm_acc.notna()&MPA.grp.notna()]; print(y.grp.value_counts().to_dict()); 
for g_ in ('CF','chronic non-CF','respiratory, unspecified'): print(g_,y[y.grp==g_].bioproject_acc.value_counts().head(14).to_dict())

# ---- List the repeats of both species and start reading the genomes
R0='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/'
for a,u in (('ng','000/006/845/GCF_000006845.1_ASM684v1/GCF_000006845.1_ASM684v1'),('pa','000/006/765/GCF_000006765.1_ASM676v1/GCF_000006765.1_ASM676v1')):
    for e in ('fna','gff'): get(f'{R0}{u}_genomic.{e}.gz',f'{CL}/{a}_ref.{e}.gz')
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
def refload(a):
    s=''.join(gzip.open(f'{CL}/{a}_ref.fna.gz','rt').read().split('>')[1].split('\n')[1:]).upper(); G=[];pr={}
    for l in gzip.open(f'{CL}/{a}_ref.gff.gz','rt'):
        if l[0]=='#': continue
        c=l.rstrip().split('\t'); at=dict(x.split('=',1) for x in c[8].split(';') if '=' in x)
        if c[2] in('gene','pseudogene'): G.append((int(c[3]),int(c[4]),c[6],at.get('locus_tag'),at.get('gene') or at.get('locus_tag')))
        elif c[2]=='CDS': pr[at.get('locus_tag')]=at.get('product')
    G=pd.DataFrame(G,columns='s e st tag gene'.split()); G['prod']=G.tag.map(pr); return s,G
def loci_of(S):
    cnt=collections.Counter(S[i:i+16] for i in range(len(S)-15)); R_=rc(S); cnt.update(R_[i:i+16] for i in range(len(R_)-15)); out=[]
    for k in range(1,10):
        mn=5 if k==1 else 4 if k==2 else 3; pe=-1
        for m in re.finditer(r'(?=(([ACGT]{%d})\2{%d,}))'%(k,mn-1),S):
            s,u=m.start(),m[2]; L=len(m[1])
            if any(k%j==0 and u==u[:j]*(k//j) for j in range(1,k)) or s<pe-k+1: continue
            e=s+L; pe=e+0
            # extend end over partial units is left in the right flank
            if s<16 or e+10>len(S): continue
            lf=S[s-16:s]; 
            if cnt[lf]!=1: continue
            out.append((s,e,k,u,L//k,lf,S[e:e+10]))
    return pd.DataFrame(out,columns='s e k u n lf rf'.split())
REFS={}; 
for a in ('ng','pa'):
    S,G=refload(a); L=loci_of(S).drop_duplicates('lf').reset_index(drop=True); REFS[a]=(S,G,L); print(a,len(S),len(G),len(L),L.k.value_counts().to_dict(),L[L.k==1].n.value_counts().to_dict())
    pickle.dump([tuple(x) for x in L[['lf','u','rf']].values],open(f'{CL}/{a}_loci.pkl','wb')); L.to_pickle(f'{CL}/{a}_L.pkl'); G.to_pickle(f'{CL}/{a}_G.pkl')
S,G,L=REFS['pa']; g=G[G.gene=='mucA'].iloc[0]; print(g.to_dict()); print(L[(L.s>=g.s-1)&(L.e<=g.e)].to_string()); S,G,L=REFS['ng']; print(G[G['prod'].fillna('').str.contains('MtrC|FarA|MtrR|efflux RND transporter periplasmic|multidrug resistance',regex=True,case=False)|G.gene.isin(['mtrC','mtrR','farA'])].to_string())
print(L[(L.u.isin(['GC','CG'])&(L.n>=6))|((L.u.isin(['T','A']))&(L.n==8))].to_string()[:1500])
def jobs(a,ids,A):
    m=A.drop_duplicates('assembly_accession').set_index('assembly_accession').ftp_path; o=[]
    for i in ids:
        p=m.get(i); 
        if isinstance(p,str) and p.startswith('http'): q=p.replace('https://ftp.ncbi.nlm.nih.gov','')+'/'+p.split('/')[-1]+'_genomic.fna.gz'; o.append((i,q))
    open(f'{CL}/{a}_jobs.tsv','w').write('\n'.join('\t'.join(z) for z in o)+'\n'); return len(o)
print(jobs('ng',MNG[MNG.asm_acc.notna()&MNG.site.notna()].asm_acc.unique(),ANG)); y=MPA[MPA.asm_acc.notna()&MPA.grp.isin(['CF','chronic non-CF','acute','environment'])]; print(jobs('pa',y.asm_acc.unique(),APA))
subprocess.Popen(f'(python3 {N}/src/clinscan.py {CL} ng 24 0.002 > {CL}/ng.log 2>&1; python3 {N}/src/clinscan.py {CL} pa 24 0.0007 > {CL}/pa.log 2>&1)',shell=True,start_new_session=True); time.sleep(25); print(open(CL+'/ng.log').read())

# ---- Relate repeat length to drug concentration in the gonorrhoea collection
print(open(CL+'/ng.log').read()[-120:])
nwk=rd('Gubbins.final_tree.tre').strip()
def parse(nw):
    par=[-1];bl=[0.];nm=[''];cur=0;i=0;n=len(nw)
    while i<n:
        c=nw[i]
        if c=='(': par.append(cur);bl.append(0.);nm.append('');cur=len(par)-1;i+=1
        elif c==',': par.append(par[cur]);bl.append(0.);nm.append('');cur=len(par)-1;i+=1
        elif c==')': cur=par[cur];i+=1
        elif c==';': break
        else:
            j=i
            while nw[j] not in '(),;': j+=1
            t=nw[i:j]; a,_,b=t.partition(':'); nm[cur]=a.strip("'"); bl[cur]=float(b) if b else 0.; i=j
    return np.array(par),np.array(bl),nm
par,bl,nm=parse(nwk); print(len(par),nm[:5]); ch=collections.defaultdict(list); [ch[p].append(i) for i,p in enumerate(par) if p>=0]
tips=[i for i in range(len(par)) if not ch[i]]; print(len(tips),bl.max())
order=[0]; [order.extend(ch[i]) for i in order]; dep=np.zeros(len(par)); 
for i in order[1:]: dep[i]=dep[par[i]]+bl[i]
ix={t:k for k,t in enumerate(tips)}; nt=len(tips); LCA=np.zeros((nt,nt),np.float32); desc={}
for i in reversed(order):
    if not ch[i]: desc[i]=np.array([ix[i]]); LCA[ix[i],ix[i]]=dep[i]
    else:
        ds=[desc.pop(c) for c in ch[i]]
        for a in range(len(ds)):
            for b in range(a): LCA[np.ix_(ds[a],ds[b])]=dep[i]; LCA[np.ix_(ds[b],ds[a])]=dep[i]
        desc[i]=np.concatenate(ds)
dt=dep[tips].astype(np.float32); DT_=dt[:,None]+dt[None,:]-2*LCA; tn=[nm[i] for i in tips]; print(tn[:3], len(set(tn)&set(ST.GWAS_ID)),len(set(tn)&set(ST.Accession)))
SS=ST.set_index('GWAS_ID').reindex(tn); print(SS.MtrC.value_counts().to_dict(),SS.FarA.value_counts().to_dict(),SS.MtrA.value_counts().to_dict(),SS.Mtr_Upregulation.value_counts().to_dict()); print(SS.Origin.value_counts().to_dict())
ac=pd.Series(AC).reindex(tn); af=pd.Series(AF).reindex(tn); cL=lambda s: np.nan if not isinstance(s,str) else len(s.replace('-',''))
SS['gc']=[(cL(v)/2 if cL(v)==cL(v) else np.nan) for v in ac]; SS['t8']=[cL(v) for v in af]; print(pd.crosstab(SS.gc,SS.MtrC)); print(pd.crosstab(SS.t8,SS.FarA)); print(SS.groupby(['gc','MtrC']).AZI_LOG.agg(['size','median','mean']))

# ---- Compare gonorrhoea isolates with their closest relatives
def orig(S,D):
    S=sorted(S); non=np.setdiff1d(np.arange(len(D)),S); mn=D[np.ix_(S,non)].min(1); par=list(range(len(S)))
    def f(a):
        while par[a]!=a: a=par[a]
        return a
    sub=D[np.ix_(S,S)]
    for a in range(len(S)):
        for b in np.flatnonzero(sub[a,:a]<=np.minimum(mn[a],mn[:a])): par[f(a)]=f(b)
    return np.array([f(a) for a in range(len(S))]),S
dr={'Azithromycin':'AZI_LOG','Ceftriaxone':'CRO_LOG','Ciprofloxacin':'CIP_LOG'}
A5=set(np.flatnonzero((SS.gc==5)&(SS.MtrC=='LOF'))); A5r=set(np.flatnonzero((SS.gc==5)&(SS.MtrC=='Intact'))); F7=set(np.flatnonzero(SS.t8==7)); F9=set(np.flatnonzero(SS.t8==9)); ALLc=set(np.flatnonzero((SS.gc==6)&(SS.MtrC=='Intact')&(SS.t8==8)&(SS.FarA=='Intact')&(SS.MtrA=='Inducible')))
rng=np.random.default_rng(1); PN=[]
for nm_,St,ct in (('mtrC 5 copies',A5,set(np.flatnonzero((SS.gc==6)&(SS.MtrC=='Intact')))),('mtrC 5 copies, frame restored',A5r,set(np.flatnonzero((SS.gc==6)&(SS.MtrC=='Intact')))),('farA 7 copies',F7,set(np.flatnonzero((SS.t8==8)&(SS.FarA=='Intact')))),('farA 9 copies',F9,set(np.flatnonzero((SS.t8==8)&(SS.FarA=='Intact'))))):
    ga,sa=orig(St,DT_); gm=dict(zip(sa,ga)); print(nm_,len(St),'origins',len(set(ga)))
    for d,c in dr.items():
        y=SS[c].values.astype(float); ctl=np.array([i for i in sorted(ct) if not np.isnan(y[i])]); r=[]
        for i in sorted(St):
            if np.isnan(y[i]): continue
            j=ctl[np.argsort(DT_[i,ctl])[:5]]; r.append((gm[i],y[i],y[j].mean(),np.median(DT_[i,j])))
        r=pd.DataFrame(r,columns='g y r d'.split()); q=r.groupby('g').mean(); dd=(q.y-q.r).values; bs=[rng.choice(dd,len(dd)).mean() for _ in range(4000)]; PN.append((nm_,d,len(r),len(q),2**dd.mean(),2**np.percentile(bs,2.5),2**np.percentile(bs,97.5),(dd<0).sum(),stats.wilcoxon(dd).pvalue if len(dd)>5 else np.nan,r.d.median()))
PN=pd.DataFrame(PN,columns='group drug isolates origins fold low high lower p dist'.split()); print(PN.round(4).to_string())
si=SS.Origin
for nm_,St in (('mtrC',A5),('farA',F7|F9)):
    v=np.isin(np.arange(len(SS)),sorted(St)); 
    for a in ('Cervix','Urethra','Rectum','Pharynx'): m=(si==a).values; print(nm_,a,v[m].sum(),m.sum(),round(100*v[m].mean(),2))
print(open(CL+'/ng.log').read()[-80:],os.path.exists(CL+'/pa.log') and open(CL+'/pa.log').read()[-80:])

# ---- Find the right address of the assemblies
subprocess.run(['pkill','-f','src/clinscan.py']); print(j[0]); print(ANG.iloc[5000][['assembly_accession','asm_name','ftp_path','wgs_master']].to_dict()); d='/'.join(j[0].split('/')[:-1])
for u in ('https://ftp.ncbi.nlm.nih.gov'+d+'/',ANG.ftp_path.iloc[5000]+'/'):
    b=get(u); print(u,b[:100],re.findall(rb'href="([^"]+)"',b)[:30])

# ---- Test the European mirror of the assemblies
MA=pd.concat([ANG,APA]).drop_duplicates('assembly_accession').set_index('assembly_accession').wgs_master
def enap(a):
    w=MA.get(a); m=re.match(r'([A-Z]{4,6})0+\.(\d+)$',str(w)); return f'/pub/databases/ena/wgs/public/{m[1][:3].lower()}/{m[1]}{int(m[2]):02d}.fasta.gz' if m else None
import random
random.seed(1); s_=random.sample([l.split('\t')[0] for l in open(CL+'/pa_jobs.tsv')],12)+random.sample([l.split('\t')[0] for l in open(CL+'/ng_jobs.tsv')],8)
for a in s_:
    p=enap(a); t0=time.time()
    try: b=urllib.request.urlopen('https://ftp.ebi.ac.uk'+p,timeout=30).read(); print(a,p,len(b),round(time.time()-t0,2),gzip.decompress(b)[:80])
    except Exception as e: print(a,p,repr(e)[:90],round(time.time()-t0,2))

# ---- Restart the reading from two mirrors
subprocess.run(['pkill','-f','src/clinscan.py']); time.sleep(1)
s=open(N+'/src/clinscan.py').read()
i=s.index('def fetch(path):'); k=s.index('def one(j):')
s=s[:i]+'''import urllib.request
def fetch(paths):
    # European mirror first, NCBI as the fallback
    err=None
    for k in range(6):
        u=paths[k%len(paths)] if k<4 else paths[-1]
        try: return urllib.request.urlopen(u,timeout=40).read()
        except Exception as e: err=repr(e)[:80]; time.sleep(.5+1.5*k)
    raise RuntimeError(err)
'''+s[k:]
s=s.replace('a,path=j\n','a,path=j[0],j[1:]\n').replace("fa=zlib.decompress(b,31)","fa=gzip.decompress(b)").replace('if n%200==0','if n%100==0'); open(N+'/src/clinscan.py','w').write(s)
rng=np.random.default_rng(7)
def jobs2(a,ids,A):
    m=A.drop_duplicates('assembly_accession').set_index('assembly_accession').ftp_path; o=[]
    for i in ids:
        p=m.get(i); q=enap(i)
        if isinstance(p,str) and p.startswith('http'): p=p.rstrip('/'); o.append('\t'.join([i]+(['https://ftp.ebi.ac.uk'+q] if q else [])+[p+'/'+p.split('/')[-1]+'_genomic.fna.gz']))
    o=[o[j] for j in rng.permutation(len(o))]; open(f'{CL}/{a}_jobs.tsv','w').write('\n'.join(o)+'\n'); return len(o)
print(jobs2('ng',MNG[MNG.asm_acc.notna()&MNG.site.notna()].asm_acc.unique(),ANG))
y=MPA[MPA.asm_acc.notna()&MPA.grp.isin(['CF','chronic non-CF','acute','environment'])].drop_duplicates('asm_acc'); pick=[]
for g_,lim in (('CF',9999),('chronic non-CF',9999),('acute',4500),('environment',1500)):
    v=y[y.grp==g_].asm_acc.values; pick+=list(v if len(v)<=lim else rng.choice(v,lim,replace=False))
print(jobs2('pa',pick,APA)); print([os.path.exists(CL+'/ng_scan.pkl')])
for a,nt,fr in (('ng',14,.002),('pa',26,.0007)): subprocess.Popen(['python3',N+'/src/clinscan.py',CL,a,str(nt),str(fr)],stdout=open(f'{CL}/{a}.log','w'),stderr=subprocess.STDOUT,start_new_session=True)
time.sleep(50); print(open(CL+'/ng.log').read()[-80:],open(CL+'/pa.log').read()[-80:])

# ---- First look at the gonorrhoea genomes read so far
from scipy import sparse
def loadscan(a):
    D=pickle.load(open(f'{CL}/{a}_scan.pkl','rb')); L=pd.read_pickle(f'{CL}/{a}_L.pkl'); ids=list(D); return D,L,ids
D,L,ids=loadscan('ng'); print(len(ids)); OUTM=np.array([D[i][0] for i in ids]); print('missing share',(OUTM==255).mean().round(3),(OUTM==254).mean().round(3),(OUTM==253).mean().round(4))
R_=L.k.values*L.n.values; same=(OUTM==R_[None,:]); print('reference length',same.mean().round(3))
g=pd.read_pickle(CL+'/ng_G.pkl'); lx=L[((L.s>=1326309)&(L.e<=1327548)&(L.k==2)&(L.n>=5))|((L.s>=1635650)&(L.e<=1636805)&(L.k==1)&(L.n>=7))]; print(lx.to_string())
for i in lx.index: print(L.loc[i,'u'],L.loc[i,'n'],collections.Counter((OUTM[:,i]/L.k[i]).tolist()).most_common(8))
mi=MNG[MNG.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').loc[ids]; maset=set(G3.Accession)|set(G4.Accession)|set(ST.GWAS_ID); mi['inMa']=mi.Run.isin(maset); print('in Ma',mi.inMa.sum()); 
for i in lx.index:
    v=OUTM[:,i]/L.k[i]; ok=v<100; print(L.loc[i,'u'],pd.crosstab(mi.site[ok&~mi.inMa],v[ok&~mi.inMa]).to_string())
print(subprocess.run(f'tail -qn1 {CL}/*.log',shell=True,capture_output=True,text=True).stdout)

# ---- First look at the Pseudomonas genomes read so far
Dp,Lp,idp=loadscan('pa'); print(len(idp)); O=np.array([Dp[i][0] for i in idp]); gp=pd.read_pickle(CL+'/pa_G.pkl'); mp=MPA[MPA.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').loc[idp]
i=Lp.index[(Lp.s==832338)][0]; v=O[:,i]; print(pd.crosstab(mp.grp,v))
print('missing',(O==255).mean().round(3),(O==254).mean().round(3),'ref',(O==(Lp.k*Lp.n).values[None]).mean().round(3))
# quick scan: Fisher, CF against acute
cf=(mp.grp=='CF').values; ct=mp.grp.isin(['acute','environment']).values; ref_=(Lp.k*Lp.n).values; gsp=gp.s.values
from bisect import bisect_right
def gat(p):
    j=bisect_right(gsp,p)-1
    return gp.gene[j] if j>=0 and gp.e[j]>=p else '-'
rs=[]
for j in range(O.shape[1]):
    w=O[:,j].astype(int); ok=w<250; w2=w[ok]; 
    if ok.sum()<300: continue
    md=collections.Counter(w2.tolist()).most_common(1)[0][0]; ch=ok&(w!=md)
    a,b=(ch&cf).sum(),(ok&~ch&cf).sum(); c,d_=(ch&ct).sum(),(ok&~ch&ct).sum()
    if a+c<5: continue
    o_,p=stats.fisher_exact([[a,b],[c,d_]]); rs.append((Lp.s[j],Lp.u[j],Lp.n[j],gat(Lp.s[j]+1),a,a+b,c,c+d_,o_,p,((w<md)&ch&cf).sum(),((w>md)&ch&cf).sum()))
rs=pd.DataFrame(rs,columns='s u n gene cf cfN ctl ctlN OR p short long'.split()); print(len(rs)); print(rs.sort_values('p').head(25).to_string()); print(subprocess.run(f'tail -qn1 {CL}/*.log',shell=True,capture_output=True,text=True).stdout)

# ---- Cross-tabulate the gonorrhoea repeats against site of infection
print(subprocess.run(f'tail -qn1 {CL}/*.log; ps aux | grep -c clinscan.py',shell=True,capture_output=True,text=True).stdout)
D,L,ids=loadscan('ng'); O=np.array([D[i][0] for i in ids]); print(len(ids))
mi=MNG[MNG.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').loc[ids]; mi['inMa']=mi.Run.isin(maset)
print(mi.columns.tolist()); print('in Ma',mi.inMa.sum())
c=[x for x in mi.columns if 'proj' in x.lower() or 'biosample' in x.lower()]; print(c)
gc_=O[:,11624]/2; ta=O[:,8798].astype(float)
for nm,v,ref in (('mtrC GC',gc_,6),('farA T',ta,8)):
    ok=v<100
    for f in (True,False):
        w=ok&(mi.inMa.values==f); print(nm,'Ma' if f else 'new'); print(pd.crosstab(mi.site[w],v[w]).to_string())
bp=c[0] if c else None
if bp: 
    w=(gc_<100)&~mi.inMa.values; t=pd.crosstab([mi[bp][w]],[mi.site[w]]); print(t.loc[t.sum(1).sort_values(ascending=False).index].head(15).to_string())

# ---- Test the site of infection within studies in the new isolates
def mh(a,b,c,d):
    # a,b case changed/unchanged; c,d control; arrays over strata; RBG variance
    a,b,c,d=[np.asarray(x,float) for x in (a,b,c,d)]; n=a+b+c+d; k=n>0; a,b,c,d,n=a[k],b[k],c[k],d[k],n[k]
    R,S=a*d/n,b*c/n; o=R.sum()/S.sum() if S.sum() else np.inf
    P,Q=(a+d)/n,(b+c)/n; v=(P*R).sum()/(2*R.sum()**2)+(P*S+Q*R).sum()/(2*R.sum()*S.sum())+(Q*S).sum()/(2*S.sum()**2)
    E=((a+b)*(a+c)/n).sum(); V=((a+b)*(c+d)*(a+c)*(b+d)/(n**2*np.maximum(n-1,1))).sum(); z=(a.sum()-E)/V**.5
    return o,np.exp(np.log(o)-1.96*v**.5),np.exp(np.log(o)+1.96*v**.5),2*stats.norm.sf(abs(z))
def strat(ch,case,ctl,st):
    f=pd.DataFrame(dict(ch=ch,case=case,ctl=ctl,st=st)); f=f[f.case|f.ctl]
    g_=f.groupby('st'); T=g_.apply(lambda x:pd.Series(dict(a=(x.ch&x.case).sum(),b=(~x.ch&x.case).sum(),c=(x.ch&x.ctl).sum(),d=(~x.ch&x.ctl).sum())),include_groups=False)
    return T
new=~mi.inMa.values
for nm,v,ref in (('mtrC GC5',gc_,6),('farA T7/9',ta,8)):
    ok=(v<100)&new; ch=(v!=ref)
    for cn,ct in (('urethra',['urethra']),('all other',['urethra','rectum','pharynx']),('rectum+pharynx',['rectum','pharynx'])):
        m=ok; T=strat(ch[m],(mi.site=='cervix').values[m],mi.site.isin(ct).values[m],mi.bioproject_acc.fillna('na').values[m])
        s_=T.sum(); fo=stats.fisher_exact([[s_.a,s_.b],[s_.c,s_.d]]); print(nm,'cervix vs',cn,s_.astype(int).tolist(),'crude %.2f p=%.2g'%fo,'stratified %.2f (%.2f-%.2f) p=%.2g'%mh(T.a,T.b,T.c,T.d))
print(mi.AST_phenotypes.notna().sum(), mi.AST_phenotypes.dropna().head(3).tolist())
print(MNG.AST_phenotypes[MNG.AST_phenotypes.notna()&MNG.asm_acc.notna()].astype(str).str.contains('azithro').sum())
print(open(CL+'/pa.log').read()[-300:]); print(subprocess.run('ps aux | grep clinscan; ls -la '+CL+'/*scan.pkl; date',shell=True,capture_output=True,text=True).stdout)

# ---- Speed up the reading and look at the validation set
import shutil
J=open(CL+'/pa_jobs.tsv').read().strip().split('\n'); done=set(pickle.load(open(CL+'/pa_scan.pkl','rb')))
rest=[l for l in J if l.split('\t')[0] not in done]; print(len(J),len(done),len(rest))
print([f for f in os.listdir(CL) if f.startswith('pa')])
open(CL+'/pa2_jobs.tsv','w').write('\n'.join(rest[::-1])+'\n')
for f in os.listdir(CL):
    if f.startswith('pa_') and f.split('pa_')[1] in ('L.pkl','G.pkl','loci.pkl'): shutil.copy(CL+'/'+f,CL+'/pa2_'+f[3:])
subprocess.Popen(['python3',N+'/src/clinscan.py',CL,'pa2','24','0.0007'],stdout=open(f'{CL}/pa2.log','w'),stderr=subprocess.STDOUT,start_new_session=True)
# Australian validation set of Ma et al., by copy number
print([ (k,len(v)) for k,v in FV.items()]); print(G4.columns.tolist(), len(G4)); 
import inspect
print(inspect.getsource(allele))
time.sleep(5); print(open(CL+'/pa2.log').read()[-300:])

# ---- Read copy number in the Australian isolates
def num(x):
    m=re.search(r'[\d.]+',str(x)); return float(m.group()) if m else np.nan
g4['azi']=g4.Azithromycin.map(num)
for gene,u,n in (('mtrC','GC',6),('farA','T',8)):
    r,a,b=ref_run(gene,u,n)
    if a<0:
        u=u.translate(str.maketrans('ACGT','TGCA'))[::-1]; r,a,b=ref_run(gene,u,n)
    al=allele(FV[gene],r,a,b); c={k:(len(x)/len(u) if isinstance(x,str) and x==u*(len(x)//len(u)) and len(x) else np.nan) for k,x in al.items()}; res[gene]=pd.Series(c)
    print(gene,u,a,b,res[gene].value_counts(dropna=False).to_dict(), collections.Counter(x for x in al.values() if not(isinstance(x,str) and x==u*(len(x)//len(u)))).most_common(4))
    j=g4.join(res[gene].rename('n'),how='left'); print(pd.crosstab(j.Origin,j.n).to_string()); print(j.groupby('n').azi.agg(['count','median',lambda x:np.exp(np.log(x).mean())]).to_string()); print(pd.crosstab(j.n,j.MtrC if gene=='mtrC' else j.FarA))
VJ=g4.join(res['mtrC'].rename('gc')).join(res['farA'].rename('t8'))
for col,ref in (('gc',6),('t8',8)):
    w=VJ[VJ[col].notna()]; ch=w[col]!=ref; ce=w.Origin=='Cervix'; ur=w.Origin.isin(['Urethra','Urine']); ot=w.Origin.isin(['Urethra','Urine','Rectum','Pharynx'])
    for nm,o in (('urethra',ur),('all',ot)):
        t=[[(ch&ce).sum(),(~ch&ce).sum()],[(ch&o).sum(),(~ch&o).sum()]]; print(col,nm,t,'%.2f %.2g'%stats.fisher_exact(t))

# ---- Repeat the site tests on the complete set and the Australian isolates
for gene,u,n in (('mtrC','GC',6),('farA','T',8)):
    FVg={k:v.replace('-','') for k,v in FV[gene].items()}; FV[gene+'_']=FVg
    r,a,b=ref_run(gene+'_',u,n); al=allele(FVg,r,a,b); res[gene]=pd.Series({k:(len(x)/len(u) if isinstance(x,str) and len(x) and x==u*(len(x)//len(u)) else np.nan) for k,x in al.items()})
    print(gene,res[gene].value_counts(dropna=False).to_dict(),collections.Counter(x for k,x in al.items() if np.isnan(res[gene][k])).most_common(4))
VJ=g4.join(res['mtrC'].rename('gc')).join(res['farA'].rename('t8')); gm=lambda x:np.exp(np.log(x).mean())
for col,ref in (('gc',6),('t8',8)):
    w=VJ[VJ[col].notna()]; print(pd.crosstab(w.Origin,w[col]).to_string()); print(w.groupby(col)[['azi']].agg(['count',gm]).to_string()); ch=w[col]!=ref; ce=w.Origin=='Cervix'
    for nm,l_ in (('urethra',['Urethra','Urine']),('all',['Urethra','Urine','Rectum','Pharynx'])):
        o=w.Origin.isin(l_); t=[[int((ch&ce).sum()),int((~ch&ce).sum())],[int((ch&o).sum()),int((~ch&o).sum())]]; print(col,nm,t,'%.2f %.2g'%stats.fisher_exact(t))
# final NCBI set
D,L,ids=loadscan('ng'); O=np.array([D[i][0] for i in ids]); mi=MNG[MNG.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').loc[ids]
v4=set(G4.index)|set(G4.get('Accession',[])); mi['inMa']=mi.Run.isin(maset)|mi.strain.isin(maset)|mi.biosample_acc.isin(maset); print(len(ids),'overlap',mi.inMa.sum()); new=~mi.inMa.values
gc_=O[:,11624]/2; ta=O[:,8798].astype(float); st_=mi.bioproject_acc.fillna('na').values
NGT={}
for nm,v,ref in (('mtrC',gc_,6),('farA',ta,8)):
    ok=(v<100)&new; ch=v!=ref; print(nm,pd.crosstab(mi.site[ok],v[ok]).to_string())
    for cn,ct_ in (('urethra',['urethra']),('all other',['urethra','rectum','pharynx']),('rectum+pharynx',['rectum','pharynx'])):
        T=strat(ch[ok],(mi.site=='cervix').values[ok],mi.site.isin(ct_).values[ok],st_[ok]); s_=T.sum(); r_=mh(T.a,T.b,T.c,T.d); NGT[nm,cn]=(s_.tolist(),r_); print(nm,'cervix vs',cn,s_.astype(int).tolist(),'crude %.2f p=%.2g'%stats.fisher_exact([[s_.a,s_.b],[s_.c,s_.d]]),'stratified %.2f (%.2f-%.2f) p=%.2g'%r_)

# ---- Scan every gonococcal repeat against site of infection
Lg=pd.read_pickle(CL+'/ng_L.pkl'); gg=pd.read_pickle(CL+'/ng_G.pkl')
def fast_mh(Ch,ok,case,ctl,st):
    # Ch,ok: genomes x loci booleans; returns per-locus MH OR, CI, p and totals
    sid=pd.factorize(st)[0]; use=case|ctl; S=sparse.csr_matrix((np.ones(use.sum()),(sid[use],np.where(use)[0])),shape=(sid.max()+1,len(st)))
    X=(Ch&ok).astype(np.float32); Y=(~Ch&ok).astype(np.float32); ca=case[:,None]; co=ctl[:,None]
    a=S@(X*ca); b=S@(Y*ca); c=S@(X*co); d=S@(Y*co); n=a+b+c+d
    with np.errstate(all='ignore'):
        z=lambda x:np.where(n>1,x,0); n_=np.where(n>0,n,1)
        R=a*d/n_; Q0=b*c/n_; R1,S1=R.sum(0),Q0.sum(0); o=R1/S1; P=(a+d)/n_; Q=(b+c)/n_
        v=(P*R).sum(0)/(2*R1**2)+(P*Q0+Q*R).sum(0)/(2*R1*S1)+(Q*Q0).sum(0)/(2*S1**2)
        E=z((a+b)*(a+c)/n_).sum(0); V=z((a+b)*(c+d)*(a+c)*(b+d)/(n_**2*np.maximum(n-1,1))).sum(0); A=z(a).sum(0); zz=(A-E)/np.sqrt(V)
    return pd.DataFrame(dict(a=a.sum(0),b=b.sum(0),c=c.sum(0),d=d.sum(0),OR=o,lo=np.exp(np.log(o)-1.96*v**.5),hi=np.exp(np.log(o)+1.96*v**.5),z=zz,p=2*stats.norm.sf(abs(zz))))
def modes(O):
    m=np.zeros(O.shape[1],int)
    for j in range(O.shape[1]):
        w=O[:,j]; w=w[w<250]; m[j]=np.bincount(w).argmax() if len(w) else 0
    return m
def locgene(L,G):
    s=G.s.values; o=np.argsort(s); s=s[o]; e=G.e.values[o]; g=G.gene.values[o]; r=[]
    for a in L.s.values:
        j=bisect_right(s,a+1)-1; r.append(g[j] if j>=0 and e[j]>=a+1 else '-')
    return r
mo=modes(O); OK=O<250; Ch=OK&(O!=mo[None]); Lg['mode']=mo; Lg['gene']=locgene(Lg,gg)
S0=fast_mh(Ch&new[:,None],OK&new[:,None],(mi.site=='cervix').values,mi.site.isin(['urethra','rectum','pharynx']).values,st_)
S0=pd.concat([Lg[['s','u','k','n','mode','gene']].reset_index(drop=True),S0],axis=1); S0['nch']=S0.a+S0.c
T1=S0[(S0.nch>=20)&(S0.a+S0.b>=200)]; print(len(T1),'tested; bonf',.05/len(T1)); print(T1.sort_values('p').head(20).round(3).to_string()); print('mtrC rank',(T1.p<=S0.p[11624]).sum(), S0.loc[11624].to_dict()); print('lambda',np.median(T1.z**2)/.4549)

# ---- Find the closest relatives of every gonococcal genome
def knn(D,ids,K=30,fmin=.003,core=False):
    from collections import Counter
    allk=np.concatenate([D[i][1] for i in ids]); u,c=np.unique(allk,return_counts=True); n=len(ids); keep=u[(c>=max(3,fmin*n))&(c<=n-3)]; print('kmers',len(u),'kept',len(keep)); del allk
    X=np.zeros((n,len(keep)),np.float32)
    for r,i in enumerate(ids):
        s=D[i][1]; p=np.searchsorted(keep,s); p[p==len(keep)]=0; X[r,p[keep[p]==s]]=1
    sz=X.sum(1); idx=np.zeros((n,K),np.int32); dist=np.zeros((n,K),np.float32)
    for a in range(0,n,1000):
        G=X[a:a+1000]@X.T; U=sz[a:a+1000,None]+sz[None]-G; J=1-G/np.maximum(U,1); J[np.arange(len(J)),np.arange(a,a+len(J))]=9
        q=np.argpartition(J,K,1)[:,:K]; w=np.take_along_axis(J,q,1); o=np.argsort(w,1); idx[a:a+1000]=np.take_along_axis(q,o,1); dist[a:a+1000]=np.take_along_axis(w,o,1)
    return idx,dist
t=time.time(); NI,ND=knn(D,ids,60); print(time.time()-t, np.quantile(ND[:,0],[.1,.5,.9]),np.quantile(ND[:,30],[.1,.5,.9])); pickle.dump((ids,NI,ND),open(CL+'/ng_knn.pkl','wb'))
print(subprocess.run(f'tail -qn1 {CL}/pa*.log; free -m|sed -n 2p',shell=True,capture_output=True,text=True).stdout)

# ---- Compare each independent change with its closest relatives by site
def origins(ch,NI,k=5):
    I=np.where(ch)[0]; par={i:i for i in I}
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i in I:
        for j in NI[i,:k]:
            if ch[j]: par[f(i)]=f(j)
    return {i:f(i) for i in I}
def matched(ch,ref,y,use,NI,st=None,m=5,k=5):
    # each independent origin against the nearest relatives that keep the usual length; y trait, use = genomes with trait
    o=origins(ch,NI,k); rows=[]
    for i,r in o.items():
        if not use[i]: continue
        c=[j for j in NI[i] if ref[j] and use[j] and (st is None or st[j]==st[i])][:m]
        if c: rows.append((r,y[i],np.mean(y[c])))
    f=pd.DataFrame(rows,columns=['o','y','c']); g_=f.groupby('o')[['y','c']].mean(); d=g_.y-g_.c; n=len(d)
    if n<5: return dict(n_or=n,y=g_.y.mean(),c=g_.c.mean(),z=np.nan,p=np.nan,all_or=len(set(o.values())))
    se=d.std(ddof=1)/n**.5; z=d.mean()/se if se>0 else 0
    return dict(n_or=n,all_or=len(set(o.values())),y=g_.y.mean(),c=g_.c.mean(),diff=d.mean(),lo=d.mean()-1.96*se,hi=d.mean()+1.96*se,z=z,p=2*stats.norm.sf(abs(z)))
yc=(mi.site=='cervix').values.astype(float); us=mi.site.isin(['cervix','urethra','rectum','pharynx']).values&new
for nm,j,ref in (('mtrC GC5',11624,12),('farA',8798,8)):
    ok=O[:,j]<250; ch=ok&(O[:,j]!=ref); rf_=ok&(O[:,j]==ref)
    print(nm,matched(ch,rf_,yc,us,NI)); print('  same study',matched(ch,rf_,yc,us,NI,st=st_))
r=[]
for j in T1.index:
    ok=OK[:,j]; x=matched(ok&(O[:,j]!=mo[j]),ok&(O[:,j]==mo[j]),yc,us,NI,st=st_); x['j']=j; r.append(x)
NGS=pd.DataFrame(r).set_index('j').join(Lg[['s','u','k','n','mode','gene']]); q=NGS[NGS.n_or>=20]; print(len(q),'loci; lambda',(np.median(q.z**2)/.4549).round(2)); print(q.sort_values('p').head(12).round(4).to_string())

# ---- Test the mucA repeat with ancestry control on the genomes read so far
def loadpa():
    D={}
    for t in ('pa','pa2'):
        f=f'{CL}/{t}_scan.pkl'
        if os.path.exists(f): D.update(pickle.load(open(f,'rb')))
    return D
Dp=loadpa(); idp=sorted(Dp); Op=np.array([Dp[i][0] for i in idp]); Lp=pd.read_pickle(CL+'/pa_L.pkl'); gp=pd.read_pickle(CL+'/pa_G.pkl')
mp=MPA[MPA.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').loc[idp]; stp=mp.bioproject_acc.fillna('na').values
mop=modes(Op); OKp=Op<250; Lp['mode']=mop; Lp['gene']=locgene(Lp,gp); jm=Lp.index[(Lp.s==832338)][0]
print(len(idp)); print(pd.crosstab(mp.grp,np.where(OKp[:,jm],Op[:,jm],99)).to_string())
t=time.time(); PI,PD_=knn(Dp,idp,60,.005); print(time.time()-t,np.quantile(PD_[:,0],[.1,.5,.9]),np.quantile(PD_[:,30],[.1,.5,.9]))
ycf=(mp.grp=='CF').values.astype(float); chg=OKp[:,jm]&(Op[:,jm]<5); rf_=OKp[:,jm]&(Op[:,jm]==5); al=np.ones(len(idp),bool)
print('G4',matched(chg,rf_,ycf,al,PI)); print('same study',matched(chg,rf_,ycf,al,PI,st=stp)); up=OKp[:,jm]&(Op[:,jm]>5); print('G6+',up.sum(),matched(up,rf_,ycf,al,PI))
e=mp.bioproject_acc=='PRJNA875460'; print('EPIC',pd.Series(Op[e.values,jm]).value_counts().to_dict()); 
w=mp.grp=='CF'; x=pd.crosstab(mp.bioproject_acc[w],np.where(OKp[w.values,jm],Op[w.values,jm],99)); print(x.loc[x.sum(axis=1).sort_values(ascending=False).index].head(15).to_string())

# ---- Check which gonorrhoea tables are at hand
print([ (k,type(v).__name__, getattr(v,'shape',None) or (len(v) if hasattr(v,'__len__') else '')) for k,v in globals().items() if not k.startswith('_') and type(v).__name__ in ('DataFrame','ndarray','dict','function') and k in ('SS','DT_','orig','pairs','PR','G3','ST','FG','FV','tips','PG','parse','M2','TT')])
print(SS.head(3).to_string()); print(inspect.getsource(orig)); 
src=open(W0+'/.cache/ncbi/src/clinscan.py').read(); 
import glob as gl; print([os.path.basename(x) for x in gl.glob(N+'/src/*')])
print([k for k,v in list(globals().items()) if type(v).__name__ in('DataFrame',) and not k.startswith('_')])

# ---- Work out what each contraction does to the protein
def fna(p):
    s=gzip.open(p,'rt').read().split('>')[1:]; return {x.split()[0]:''.join(x.split('\n')[1:]).upper() for x in s}
cod_={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[i*16+j*4+k] for i,a in enumerate('TCAG') for j,b in enumerate('TCAG') for k,c in enumerate('TCAG')}
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def tr(s):
    p=''.join(cod_.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)); return p.split('*')[0]
rn=list(fna(CL+'/ng_ref.fna.gz').values())[0]; rp_=list(fna(CL+'/pa_ref.fna.gz').values())[0]
print(gg[gg.gene.isin(['mtrC','farA'])].to_string()); print(gp[gp.gene=='mucA'].to_string())
def effect(ref,G,gene,s,e,unit,name):
    g=G[G.gene==gene].iloc[0]; a,b=int(g.s)-1,int(g.e); st=g.get('strand',g.get('st','+'))
    print(name,'gene',a,b,st,'rep',ref[s-2:e+2])
    for d in (-2,-1,0,1,2):
        seq=ref[a:s]+unit*((e-s)//len(unit)+d)+ref[e:b+900]
        if st in('-',-1): seq2=rc(ref[max(0,a-900):s]+unit*((e-s)//len(unit)+d)+ref[e:b]); q=tr(seq2)
        else: q=tr(seq)
        off=(b-e if st in('-',-1) else s-a)
        print('  copies',(e-s)//len(unit)+d,'protein',len(q),'repeat at codon',off//3+1, 'of', len(q))
r_=Lg.loc[11624]; effect(rn,gg,'mtrC',int(r_.s),int(r_.e),r_.u,'mtrC'); r_=Lg.loc[8798]; effect(rn,gg,'farA',int(r_.s),int(r_.e),r_.u,'farA'); r_=Lp.loc[jm]; effect(rp_,gp,'mucA',int(r_.s),int(r_.e),r_.u,'mucA')
print(subprocess.run(f'tail -qn1 {CL}/pa*.log',shell=True,capture_output=True,text=True).stdout)

# ---- Compare drug concentrations at each independent origin
# one row per independent origin: its geometric-mean MIC against the five closest relatives with the usual copy number (Ma et al. tree)
D_=DT_; tip=list(SS.index); lab=['Azithromycin','Ceftriaxone','Ciprofloxacin']
def by_origin(ch,ref,name):
    o,Sx=orig(np.where(ch)[0],D_); out=[]
    refi=np.where(ref)[0]
    for i,r in zip(Sx,o):
        for dr in lab:
            m=pd.to_numeric(SS[dr],errors='coerce').values
            if not m[i]>0: continue
            c=refi[m[refi]>0]; c=c[np.argsort(D_[i,c])[:5]]; out.append((name,r,dr,np.log2(m[i]),np.log2(m[c]).mean()))
    f=pd.DataFrame(out,columns=['group','o','drug','own','rel']); return f.groupby(['group','drug','o'])[['own','rel']].mean().reset_index()
gcv,t8v=SS.gc.values,SS.t8.values; lof=(SS.MtrC=='LOF').values
sets=[('mtrC 5 copies',(gcv==5)&lof,(gcv==6)&~lof),('mtrC 5 copies, frame restored',(gcv==5)&~lof,(gcv==6)&~lof),('farA 7 copies',(t8v==7)&(gcv!=5),(t8v==8)&(gcv!=5)),('farA 9 copies',(t8v==9)&(gcv!=5),(t8v==8)&(gcv!=5))]
BO=pd.concat([by_origin(c,r,n) for n,c,r in sets]); 
fs=[]
for (g_,d),v in BO.groupby(['group','drug'],sort=False):
    x=(v.own-v.rel).values; n=len(x); se=x.std(ddof=1)/n**.5 if n>1 else np.nan; tq=stats.t.ppf(.975,n-1) if n>1 else np.nan
    p=stats.wilcoxon(x).pvalue if n>5 else np.nan; fs.append((g_,d,n,2**x.mean(),2**(x.mean()-tq*se),2**(x.mean()+tq*se),(x<0).sum(),p))
FS=pd.DataFrame(fs,columns=['group','drug','origins','fold','low','high','lower_in','p']); print(FS.round(4).to_string())
for n,c,r in sets: print(n,c.sum(),len(set(orig(np.where(c)[0],D_)[0])))

# ---- Scan every Pseudomonas repeat against cystic fibrosis with ancestry control
from scipy.sparse.csgraph import connected_components
def matched2(ch,ref,y,use,NI,st=None,m=5,k=5):
    I=np.where(ch)[0]; n0=len(ch)
    if len(I)<5: return None
    nb=NI[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; b=nb[e]; pos=np.full(n0,-1); pos[I]=np.arange(len(I))
    nc,lab_=connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[b])),shape=(len(I),)*2),directed=False)
    u=use[I]; I=I[u]; lab_=lab_[u]; 
    if not len(I): return None
    NN=NI[I]; ok=ref[NN]&use[NN]
    if st is not None: ok&=(st[NN]==st[I][:,None])
    ok&=np.cumsum(ok,1)<=m; c=ok.sum(1); h=c>0; I,lab_,ok,c,NN=I[h],lab_[h],ok[h],c[h],NN[h]
    if len(I)<5: return None
    cm=(y[NN]*ok).sum(1)/c; f=pd.DataFrame(dict(o=lab_,y=y[I],c=cm)).groupby('o').mean(); d=(f.y-f.c).values; n=len(d)
    if n<5: return dict(all_or=nc,n_or=n,y=f.y.mean(),c=f.c.mean(),diff=d.mean())
    se=d.std(ddof=1)/n**.5; z=d.mean()/se if se>0 else 0.
    return dict(all_or=nc,n_or=n,y=f.y.mean(),c=f.c.mean(),diff=d.mean(),lo=d.mean()-1.96*se,hi=d.mean()+1.96*se,z=z,p=2*stats.norm.sf(abs(z)))
print(matched2(chg,rf_,ycf,al,PI)); stn=pd.factorize(stp)[0]; print(matched2(chg,rf_,ycf,al,PI,st=stn))
t=time.time(); rr=[]
for j in range(Op.shape[1]):
    ok=OKp[:,j]; w=Op[:,j]
    if ok.sum()<2000: continue
    for nm,c in (('any',ok&(w!=mop[j])),('shorter',ok&(w<mop[j])),('longer',ok&(w>mop[j]))):
        if c.sum()<20: continue
        x=matched2(c,ok&(w==mop[j]),ycf,al,PI)
        if x and x['n_or']>=10: rr.append(dict(j=j,change=nm,genomes=int(c.sum()),**x))
PS=pd.DataFrame(rr).join(Lp[['s','u','k','n','mode','gene']],on='j'); print(time.time()-t,len(PS),PS.groupby('change').size().to_dict())
for nm in('any','shorter','longer'):
    q=PS[PS.change==nm]; print(nm,'lambda',round(np.median(q.z.dropna()**2)/.4549,2)); print(q.sort_values('p').head(14)[['s','u','n','gene','genomes','all_or','n_or','y','c','diff','z','p']].to_string())

# ---- Count independent gains and losses at every Pseudomonas repeat
def norig(ch,NI,k=5):
    I=np.where(ch)[0]
    if not len(I): return 0
    nb=NI[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I)); return connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False)[0]
def spectrum(O,OK,mo,L,NI,cf,minok=.8):
    r=[]
    for j in range(O.shape[1]):
        ok=OK[:,j]
        if ok.mean()<minok: continue
        w=O[:,j]; k=L.k[j]; major=(w[ok]==mo[j]).mean(); r.append((j,major,norig(ok&(w==mo[j]-k),NI),norig(ok&(w==mo[j]+k),NI),norig(ok&cf&(w==mo[j]-k),NI),norig(ok&cf&(w==mo[j]+k),NI)))
    f=pd.DataFrame(r,columns=['j','major','short','long','short_cf','long_cf']).join(L[['s','u','k','n','mode','gene']],on='j'); f['nm']=f['mode']/f.k; return f
t=time.time(); SP=spectrum(Op,OKp,mop,Lp,PI,ycf==1); print(time.time()-t,len(SP))
SP['cls']=np.where((SP.k==1)&SP.u.isin(['G','C']),'GC',np.where(SP.k==1,'AT',SP.k.astype(str)+' bp'))
q=SP[(SP.major>.8)]; print(q[q.cls.isin(['GC','AT'])].groupby(['cls','nm'])[['short','long']].agg(['count','median','mean','max']).round(2).to_string())
g5=q[(q.cls=='GC')&(q.nm==5)].sort_values('short',ascending=False); print(len(g5)); print(g5.head(8).to_string())

# ---- Get predicted structures of the two proteins
import urllib.request as ur
for a in ('P38107','P43505'):
    for v in (6,4):
        try:
            b=ur.urlopen(f'https://alphafold.ebi.ac.uk/files/AF-{a}-F1-model_v{v}.pdb',timeout=30).read(); open(f'{CL}/{a}.pdb','wb').write(b); print(a,v,len(b),b[:200].decode()[:160]); break
        except Exception as e: print(a,v,repr(e)[:100])
def pdbca(p):
    r=[(int(l[22:26]),l[17:20],float(l[30:38]),float(l[38:46]),float(l[46:54]),float(l[60:66])) for l in open(p) if l.startswith('ATOM') and l[12:16].strip()=='CA']; return r
t1=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
CA={a:pdbca(f'{CL}/{a}.pdb') for a in ('P38107','P43505') if os.path.exists(f'{CL}/{a}.pdb')}
for a,v in CA.items(): print(a,len(v),''.join(t1[x[1]] for x in v)[:60],np.mean([x[5] for x in v]))
print(tr(rp_[831913:832498])[:60]); print(tr(rc(rn[1326309:1327548]))[:60]); print(subprocess.run('head -40 '+N+'/src/ribbon.py',shell=True,capture_output=True,text=True).stdout)

# ---- Count independent gains and losses at every gonococcal repeat
SN=spectrum(O,OK,mo,Lg,NI,np.zeros(len(ids),bool)); SN['cls']=np.where((SN.k==1)&SN.u.isin(['G','C']),'GC',np.where(SN.k==1,'AT',SN.k.astype(str)+' bp'))
print(len(SN)); print(SN[SN.k==2].sort_values('short',ascending=False).head(6).to_string()); x=SN[SN.k==2]; print('dinucs',len(x),x.short.median(),x.short.describe().to_dict()); print(SN[(SN.k==1)&(SN.nm==8)&(SN.major>.8)][['short','long']].describe().to_string()); print(SN[SN.gene=='farA'].to_string())
# frame in new isolates: is the gene restored? changes elsewhere are not read, so report the length only
print('new origins',norig((O[:,11624]==10)&new,NI)); print(pd.Series(O[:,11624][new]).value_counts().to_dict())
print(subprocess.run(f'tail -qn1 {CL}/pa*.log',shell=True,capture_output=True,text=True).stdout)

# ---- Join the two halves of the Pseudomonas set
time.sleep(60); Dp=loadpa(); allj=[l.split('\t')[0] for l in J]; print(len(Dp),len(allj),len(set(allj)-set(Dp)))
if len(set(allj)-set(Dp))<60:
    subprocess.run(['pkill','-f','src/clinscan.py']); pickle.dump(Dp,open(CL+'/pa_all.pkl','wb'))
    for f in('pa_scan.pkl','pa2_scan.pkl'): os.remove(CL+'/'+f)
    print('stopped')

# ---- Assemble the full Pseudomonas set and find closest relatives
idp=sorted(Dp); Op=np.array([Dp[i][0] for i in idp]); OKp=Op<250; rd=OKp.mean(1); bp=np.array([Dp[i][2] for i in idp]); print(np.quantile(rd,[0,.01,.05,.5]),np.quantile(bp,[0,.01,.99,1]))
keep=(rd>=.6)&(bp>5.2e6)&(bp<8.5e6); print('kept',keep.sum(),'of',len(keep)); idp=[i for i,k in zip(idp,keep) if k]; Op,OKp=Op[keep],OKp[keep]
mp=MPA[MPA.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').loc[idp]; stp=mp.bioproject_acc.fillna('na').values; stn=pd.factorize(stp)[0]
mop=modes(Op); Lp['mode']=mop; ycf=(mp.grp=='CF').values.astype(float); al=np.ones(len(idp),bool)
CT=pd.crosstab(mp.grp,np.where(OKp[:,jm],Op[:,jm],99)); print(CT.to_string())
PI,PD_=knn(Dp,idp,60,.005); pickle.dump((idp,PI,PD_),open(CL+'/pa_knn.pkl','wb')); print(np.quantile(PD_[:,0],[.1,.5,.9]),np.quantile(PD_[:,30],[.1,.5,.9]))

# ---- Test mucA and all other repeats on the full set
W5=OKp[:,jm]&(Op[:,jm]==5); G4_=OKp[:,jm]&(Op[:,jm]==4); G6_=OKp[:,jm]&(Op[:,jm]>5); grp=mp.grp.values
print('origins',norig(G4_,PI),norig(G6_,PI)); 
for g_ in ('CF','chronic non-CF','acute','environment'): m=grp==g_; print(g_,'n',(m&OKp[:,jm]).sum(),'G4',(m&G4_).sum(),'origins',norig(m&G4_,PI),'projects',len(set(stp[m&G4_])),'G6+',(m&G6_).sum())
RM={}
RM['all']=matched2(G4_,W5,ycf,al,PI); RM['same study']=matched2(G4_,W5,ycf,al,PI,st=stn); ych=(np.isin(grp,['CF','chronic non-CF'])).astype(float); RM['chronic any']=matched2(G4_,W5,ych,al,PI); nocf=grp!='CF'; RM['chronic nonCF vs acute/env']=matched2(G4_,W5,(grp=='chronic non-CF').astype(float),nocf,PI)
for k,v in RM.items(): print(k,{a:round(float(b),4) if abs(float(b))>1e-3 else float('%.3g'%float(b)) for a,b in v.items()})
T=strat(G4_[W5|G4_],(grp=='CF')[W5|G4_],np.isin(grp,['acute','environment'])[W5|G4_],stp[W5|G4_]); s_=T.sum(); print('crude CF vs acute+env',s_.tolist(),stats.fisher_exact([[s_.a,s_.b],[s_.c,s_.d]]))
rr=[]
for j in range(Op.shape[1]):
    ok=OKp[:,j]; w=Op[:,j]
    if ok.mean()<.5: continue
    for nm,c in (('any',ok&(w!=mop[j])),('shorter',ok&(w<mop[j])),('longer',ok&(w>mop[j]))):
        if c.sum()<20: continue
        x=matched2(c,ok&(w==mop[j]),ycf,al,PI)
        if x and x['n_or']>=20: rr.append(dict(j=j,change=nm,genomes=int(c.sum()),**x))
PS=pd.DataFrame(rr).join(Lp[['s','e','u','k','n','mode','gene']],on='j'); print(PS.groupby('change').size().to_dict())
for nm in('any','shorter','longer'):
    q=PS[PS.change==nm]; print(nm,'lambda',round(np.median(q.z.dropna()**2)/.4549,2)); print(q.sort_values('p').head(10)[['s','u','n','gene','genomes','all_or','n_or','y','c','diff','z','p']].to_string())
SP=spectrum(Op,OKp,mop,Lp,PI,ycf==1); SP['cls']=np.where((SP.k==1)&SP.u.isin(['G','C']),'GC',np.where(SP.k==1,'AT',SP.k.astype(str)+' bp'))
g5=SP[(SP.cls=='GC')&(SP.nm==5)&(SP.major>.8)].sort_values('short',ascending=False); print(len(g5),g5.short.median(),g5.short.quantile(.99)); print(g5.head(5).to_string())

# ---- Check whether general hypermutation explains the mucA result
gcL=np.where((Lp.k==1)&Lp.u.isin(['G','C'])&(OKp.mean(0)>.7))[0]; gcL=gcL[gcL!=jm]; nn=PI[:,0]
diff=(OKp[:,gcL]&OKp[nn][:,gcL]&(Op[:,gcL]!=Op[nn][:,gcL])).sum(1); dn=PD_[:,0]
bins=pd.cut(dn,[-1,.002,.005,.01,.02,.05]); t=pd.DataFrame(dict(grp=grp,b=bins,d=diff,hi=diff>=10)); print(t.groupby(['b','grp'],observed=True).d.agg(['count','median','mean']).join(t.groupby(['b','grp'],observed=True).hi.mean()).round(3).to_string())
close=dn<.01; print('share with 10 or more, close relatives only'); B=t[close].groupby('grp').hi.agg(['sum','count']); print(B); a_=B.loc['CF']; c_=B.drop('CF').sum(); print(stats.fisher_exact([[a_['sum'],a_['count']-a_['sum']],[c_['sum'],c_['count']-c_['sum']]]))
lowb=diff<=2; print('low burden: G4 by group',{g_:(int((lowb&G4_&(grp==g_)).sum()),int((lowb&(G4_|W5)&(grp==g_)).sum())) for g_ in set(grp)}); hb=(diff>=10)&close; print('high burden CF G4',(hb&G4_&(grp=='CF')).sum(),(hb&(G4_|W5)&(grp=='CF')).sum(),'other close CF',(~hb&close&G4_&(grp=='CF')).sum(),(~hb&close&(G4_|W5)&(grp=='CF')).sum())
# independent origins as a share of genomes; same for the next tracts
print(SP[(SP.cls=='GC')&(SP.nm==5)&(SP.major>.8)].short.describe()); print((SP[SP.nm<=5].short>=261).sum(), SP.sort_values('short',ascending=False).head(5).to_string())
import collections
print('G4 by study',collections.Counter(stp[G4_&(grp=='CF')]).most_common(8)); print('countries',mp.geo_loc_name[G4_].astype(str).str.split(':').str[0].nunique(), mp.geo_loc_name[G4_].astype(str).str.split(':').str[0].value_counts().head(20).to_dict())

# ---- Combine the three gonorrhoea sets by site of infection
def wil(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=p+z*z/2/n; h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n); return p,(c-h)/d,(c+h)/d
G4set=set(G4.index)|set(G4.get('Accession',pd.Series(dtype=str)))
fram=[]; m1=pd.DataFrame(dict(ch=SS.gc==5,ok=SS.gc.notna(),site=SS.Origin.astype(str).str.lower().replace({'urine':'urethra'}),st='g:'+SS.Reference.astype(str),set_='Global')); m1=m1[m1.ok]
m2_=pd.DataFrame(dict(ch=VJ.gc==5,ok=VJ.gc.notna(),site=VJ.Origin.astype(str).str.lower().replace({'urine':'urethra'}),st='aus',set_='Australia')); m2_=m2_[m2_.ok]
v=O[:,11624]; m3=pd.DataFrame(dict(ch=v==10,ok=(v<250)&new,site=mi.site.values,st=['n:'+x for x in st_],set_='New')); m3=m3[m3.ok]
print(len(set(m1.index)&set(m2_.index)))
AL=pd.concat([m1,m2_,m3]); AL=AL[AL.site.isin(['cervix','urethra','rectum','pharynx'])]
SITE=AL.groupby(['set_','site']).ch.agg(['sum','count']).reset_index(); SITE[['share','low','high']]=[wil(a,b) for a,b in zip(SITE['sum'],SITE['count'])]; print(SITE.round(4).to_string())
SOR=[]
for s_,q in list(AL.groupby('set_'))+[('All',AL)]:
    T=strat(q.ch.values,(q.site=='cervix').values,(q.site!='cervix').values,q.st.values); tt=T.sum(); r_=mh(T.a,T.b,T.c,T.d); SOR.append((s_,*tt.astype(int),*r_)); 
SOR=pd.DataFrame(SOR,columns='set a b c d OR low high p'.split()); print(SOR.to_string())
# the same for farA
f1=pd.DataFrame(dict(ch=SS.t8!=8,ok=SS.t8.notna(),site=m1.site.reindex(SS.index) if False else SS.Origin.astype(str).str.lower().replace({'urine':'urethra'}),st='g:'+SS.Reference.astype(str),set_='Global')); f2=pd.DataFrame(dict(ch=VJ.t8!=8,ok=VJ.t8.notna(),site=VJ.Origin.astype(str).str.lower().replace({'urine':'urethra'}),st='aus',set_='Australia')); v=O[:,8798]; f3=pd.DataFrame(dict(ch=v!=8,ok=(v<250)&new,site=mi.site.values,st=['n:'+x for x in st_],set_='New'))
FL=pd.concat([x[x.ok] for x in (f1,f2,f3)]); FL=FL[FL.site.isin(['cervix','urethra','rectum','pharynx'])]; SITF=FL.groupby(['set_','site']).ch.agg(['sum','count']).reset_index(); SITF[['share','low','high']]=[wil(a,b) for a,b in zip(SITF['sum'],SITF['count'])]; SOF=[]
for s_,q in list(FL.groupby('set_'))+[('All',FL)]:
    T=strat(q.ch.values,(q.site=='cervix').values,(q.site!='cervix').values,q.st.values); SOF.append((s_,*T.sum().astype(int),*mh(T.a,T.b,T.c,T.d)))
SOF=pd.DataFrame(SOF,columns='set a b c d OR low high p'.split()); print(SITF.round(3).to_string()); print(SOF.to_string())
# overall count of independent contractions in the isolates outside the two published sets, and the Australian MIC contrast
xa=VJ[VJ.gc.notna()&VJ.azi.notna()]; l5,l6=np.log2(xa.azi[xa.gc==5]),np.log2(xa.azi[xa.gc==6]); tt=stats.ttest_ind(l5,l6,equal_var=False); ci=tt.confidence_interval(); print('Aus',len(l5),2**(l5.mean()-l6.mean()),2**ci.low,2**ci.high,tt.pvalue)

# ---- Collect the numbers for the figures
print('new without run accession',int(mi.Run[new].isna().sum()),'projects',mi.bioproject_acc[new].nunique(),'countries',mi.geo_loc_name[new].astype(str).str.split(':').str[0].nunique()); print('Pa projects',mp.bioproject_acc.nunique(), 'dates', mp.collection_date.astype(str).str[:4].replace('nan',np.nan).dropna().agg(['min','max']).tolist())
SRCB=[]
for g_ in ('CF','chronic non-CF','acute','environment'):
    m=(grp==g_)&(G4_|W5|G6_); k=int((m&G4_).sum()); n=int(m.sum()); SRCB.append((g_,k,n,*wil(k,n),norig(m&G4_,PI),int((m&G6_).sum())))
SRCB=pd.DataFrame(SRCB,columns='group k n share low high origins expanded'.split()); print(SRCB.round(4).to_string())
# comparison with closest relatives, four contrasts
MC=pd.DataFrame([dict(contrast=k,**v) for k,v in RM.items()]); print(MC.round(4).to_string())
lowm=lowb&(G4_|W5); x=matched2(G4_&lowb,W5,ycf,al,PI); print('low-burden contraction',x); MC=pd.concat([MC,pd.DataFrame([dict(contrast='at most two other changes',**x)])],ignore_index=True)
BUR=t[t.b.notna()].groupby(['b','grp'],observed=True).hi.agg(['sum','count']).reset_index(); BUR[['share','low','high']]=[wil(a,b) for a,b in zip(BUR['sum'],BUR['count'])]; BUR['b']=BUR.b.astype(str)
B[['share','low','high']]=[wil(a,b) for a,b in zip(B['sum'],B['count'])]; print(B)
w=(grp=='CF')&(G4_|W5|G6_); STU=pd.DataFrame(dict(st=stp[w],g=G4_[w])).groupby('st').g.agg(['sum','count']).sort_values('count',ascending=False); print(len(STU),(STU['sum']>0).sum(),STU.head(12).to_string())
pt=BO[(BO.group=='mtrC 5 copies')&(BO.drug=='Azithromycin')]
FD=dict(pairs=pt,fs=FS,site=SITE,sor=SOR,sitf=SITF,sof=SOF,gain_ng=SN,gain_pa=SP,src=SRCB,mc=MC,scan=PS,ngscan=NGS.reset_index(),bur=BUR,burall=B.reset_index(),stu=STU.reset_index(),glen=len(rp_)); pickle.dump(FD,open(CL+'/figdata.pkl','wb'))
print(2**pt.own.mean(),2**pt.rel.mean(),len(pt)); print(PS[(PS.gene=='mucA')&(PS.s==832338)][['change','z','p','n_or']].to_string()); print('tests',(PS.change=='shorter').sum())

# ---- Check overlap between the new and the published isolates
nr=new&mi.Run.isna().values; z=mi[nr].copy(); z['g5']=gc_[nr]==5; t=z.groupby('bioproject_acc').agg(n=('g5','size'),g5=('g5','sum'),cerv=('site',lambda s:(s=='cervix').sum())); t['g5c']=z[z.site=='cervix'].groupby('bioproject_acc').g5.sum(); print(t.sort_values('n',ascending=False).head(14).to_string())
maBS=set(MNG[MNG.Run.isin(maset)].biosample_acc); print('Ma runs found in NCBI table',MNG.Run.isin(maset).sum(),'biosamples',len(maBS)); print('new sharing biosample',mi.biosample_acc[new].isin(maBS).sum())
print(z[z.g5&(z.site=='cervix')][['strain','bioproject_acc','biosample_acc','collection_date','geo_loc_name']].to_string())
print(SS.Reference.value_counts().to_dict()); print(SS[(SS.Origin=='Cervix')].Reference.value_counts().to_dict())
# any "new" genome that is practically identical to one of the earlier set?
INM=np.where(mi.inMa.values)[0]; s=set(INM); near=np.array([ND[i][[k for k,j in enumerate(NI[i]) if j in s][:1]].min() if any(j in s for j in NI[i]) else 9 for i in range(len(ids))]); print('new with near-identical earlier',(near[new]<.002).sum(),(near[nr]<.002).sum())
print(z.strain.head(10).tolist()); print([x for x in list(maset)[:20]])

# ---- Repeat the site test with stricter independence from the published sets
mp_ma=MNG[MNG.Run.isin(maset)].bioproject_acc.value_counts(); print(len(mp_ma),mp_ma.head(20).to_dict()); 
gcgs=mi.strain.astype(str).str.match(r'^(GCGS|AUNG)\d+'); print('GCGS/AUNG names',(gcgs&new).sum(), mi.bioproject_acc[gcgs&new].value_counts().to_dict())
new2=new&~mi.bioproject_acc.isin(set(mp_ma.index)|{'PRJEB2999','PRJEB2090'}).values&~gcgs.values; print('new',new.sum(),'strict',new2.sum())
def sitetab(mask,col,bad):
    v=O[:,col]; q=pd.DataFrame(dict(ch=v==bad if bad else v!=8,ok=(v<250)&mask,site=mi.site.values,st=st_)); q=q[q.ok&q.site.isin(['cervix','urethra','rectum','pharynx'])]; T=strat(q.ch.values,(q.site=='cervix').values,(q.site!='cervix').values,q.st.values); return q,T
for nm,mk in (('all new',new),('strict',new2),('strict minus Saskatchewan',new2&(st_!='PRJNA988098')),('strict Saskatchewan',new2&(st_=='PRJNA988098'))):
    q,T=sitetab(mk,11624,10); print(nm,T.sum().astype(int).tolist(),[round(float(x),4) for x in mh(T.a,T.b,T.c,T.d)])
q,T=sitetab(new2,8798,None); print('farA strict',T.sum().astype(int).tolist(),mh(T.a,T.b,T.c,T.d)); print('origins strict',norig((O[:,11624]==10)&new2,NI),((O[:,11624]==10)&new2).sum()); print('cervix G5 origins',norig((O[:,11624]==10)&new2&(mi.site=='cervix').values,NI)); print('projects',len(set(st_[new2])),mi.geo_loc_name[new2].astype(str).str.split(':').str[0].nunique())

# ---- Update the site results with the stricter set
def rebuild(A0,B0,col,isbad):
    v=O[:,col]; m3=pd.DataFrame(dict(ch=isbad(v),ok=(v<250)&new2,site=mi.site.values,st=['n:'+x for x in st_],set_='New')); q=pd.concat([A0,B0,m3[m3.ok]]); q=q[q.site.isin(['cervix','urethra','rectum','pharynx'])]
    S=q.groupby(['set_','site']).ch.agg(['sum','count']).reset_index(); S[['share','low','high']]=[wil(a,b) for a,b in zip(S['sum'],S['count'])]; R=[]
    qs=list(q.groupby('set_'))+[('All',q)]+[('New without one Canadian collection',q[(q.set_=='New')&(q.st!='n:PRJNA988098')]),('All without one Canadian collection',q[q.st!='n:PRJNA988098'])]
    for s_,x in qs: T=strat(x.ch.values,(x.site=='cervix').values,(x.site!='cervix').values,x.st.values); R.append((s_,*T.sum().astype(int),*mh(T.a,T.b,T.c,T.d)))
    return S,pd.DataFrame(R,columns='set a b c d OR low high p'.split())
SITE,SOR=rebuild(m1,m2_,11624,lambda v:v==10); SITF,SOF=rebuild(f1[f1.ok],f2[f2.ok],8798,lambda v:v!=8)
print(SITE.round(4).to_string()); print(SOR.to_string()); print(SOF.to_string())
us=mi.site.isin(['cervix','urethra','rectum','pharynx']).values&new2; r=[]; stnn=pd.factorize(st_)[0]
for j in range(O.shape[1]):
    ok=OK[:,j]; c=ok&(O[:,j]!=mo[j])
    if (c&us).sum()<20 or ok.mean()<.5: continue
    x=matched2(c,ok&(O[:,j]==mo[j]),yc,us,NI,st=stnn)
    if x and x['n_or']>=20: r.append(dict(j=j,**x))
NGS=pd.DataFrame(r).join(Lg[['s','u','k','n','mode','gene']],on='j'); print(len(NGS)); print(NGS.sort_values('p').head(6).to_string()); print(NGS[NGS.gene.isin(['mtrC','farA'])].to_string())
FD.update(site=SITE,sor=SOR,sitf=SITF,sof=SOF,ngscan=NGS); pickle.dump(FD,open(CL+'/figdata.pkl','wb'))

# ---- Check the grouping of isolates by source
s=(mp.host_disease.fillna('').astype(str)+' | '+mp.isolation_source.fillna('').astype(str)).str.lower()
c0=grp=='chronic non-CF'; chron=s.str.contains('bronchiec|copd|chronic|ciliary|obstructive'); print('chronic by words',(c0&chron).sum(),'rest',(c0&~chron).sum()); print(s[c0&~chron].value_counts().head(15).to_dict()); print(s[c0&chron].value_counts().head(25).to_dict())
a0=grp=='acute'; print('acute respiratory',s[a0&s.str.contains('sput|pneum|resp|trach|bronch|lung|bal|asp')].value_counts().head(12).to_dict(),(a0&s.str.contains('sput|pneum|resp|trach|bronch|lung|bal|asp')).sum()); print(s[a0].value_counts().iloc[12:60].to_dict()); print(s[a0&G4_].to_dict())

# ---- Correct the source groups and repeat every Pseudomonas test
g0=grp.copy(); assert not s[g0=='CF'].str.contains('non-c|non c').any(), s[(g0=='CF')&s.str.contains('non-c|non c')].value_counts().head()
rest=c0&~chron.values; inv=s.str.contains(r'\| (?:urine|blood|pus|cvc|drainage|ascitic|cerebrospinal)').values
grp=np.where(rest&inv,'acute',np.where(rest,'excluded',g0)); use=grp!='excluded'; print(pd.Series(grp).value_counts().to_dict())
ycf=(grp=='CF').astype(float); RD=OKp[:,jm]&use
def P_(d): return {a:float('%.4g'%b) for a,b in d.items()}
SRCB=[]
for g_ in ('CF','chronic non-CF','acute','environment'):
    m=(grp==g_)&(G4_|W5|G6_); k=int((m&G4_).sum()); n=int(m.sum()); SRCB.append((g_,k,n,*wil(k,n),norig(m&G4_,PI),int((m&G6_).sum())))
SRCB=pd.DataFrame(SRCB,columns='group k n share low high origins expanded'.split()); print(SRCB.round(4).to_string()); print('origins all',norig(G4_,PI),'usable genomes',use.sum())
close=(dn<.01)&use; diff_=diff; lowb=diff_<=2
RM={}; RM['all']=matched2(G4_,W5,ycf,use,PI); RM['same study']=matched2(G4_,W5,ycf,use,PI,st=stn); RM['at most two other changes']=matched2(G4_&lowb,W5,ycf,use,PI); RM['chronic nonCF vs acute/env']=matched2(G4_,W5,(grp=='chronic non-CF').astype(float),use&(grp!='CF'),PI)
for k,v in RM.items(): print(k,P_(v))
MC=pd.DataFrame([dict(contrast=k,**v) for k,v in RM.items()])
rr=[]
for j in range(Op.shape[1]):
    ok=OKp[:,j]; w=Op[:,j]
    if ok.mean()<.5: continue
    for nm,c in (('any',ok&(w!=mop[j])),('shorter',ok&(w<mop[j])),('longer',ok&(w>mop[j]))):
        if (c&use).sum()<20: continue
        x=matched2(c,ok&(w==mop[j]),ycf,use,PI)
        if x and x['n_or']>=20: rr.append(dict(j=j,change=nm,genomes=int((c&use).sum()),**x))
PS=pd.DataFrame(rr).join(Lp[['s','e','u','k','n','mode','gene']],on='j'); print(PS.groupby('change').size().to_dict())
for nm in('shorter','longer','any'):
    q=PS[PS.change==nm]; print(nm,'lambda',round(np.median(q.z.dropna()**2)/.4549,2),'over bonf',(q.p<.05/len(q)).sum(),'neg',((q.p<.05/len(q))&(q['diff']<0)).sum()); print(q.sort_values('p').head(4)[['s','u','n','gene','genomes','all_or','n_or','y','c','p']].to_string())
t=pd.DataFrame(dict(grp=grp,hi=diff_>=10)); B=t[close].groupby('grp').hi.agg(['sum','count']); B[['share','low','high']]=[wil(a,b) for a,b in zip(B['sum'],B['count'])]; print(B); q=B.loc[['acute','environment'],['sum','count']].sum(); print('acute+env',q.tolist(),q['sum']/q['count'])
print('low-burden G4',{g_:(int((lowb&G4_&(grp==g_)).sum()),int((lowb&(G4_|W5)&(grp==g_)).sum())) for g_ in set(grp)}); print('projects',mp.bioproject_acc[use].nunique())
b=BO; FD.update(src=SRCB,mc=MC,scan=PS,burall=B.reset_index()); FD.pop('bur',None); pickle.dump(FD,open(CL+'/figdata.pkl','wb')); pd.DataFrame(dict(acc=idp,group=grp,study=stp,copies=np.where(OKp[:,jm],Op[:,jm],0),changed_tracts=diff_,dist=dn)).to_pickle(CL+'/pa_iso.pkl')

# ---- Tables behind the figure panels
sh=lambda d,**k:d.rename(columns=k)
gn={'CF':'cystic fibrosis','chronic non-CF':'bronchiectasis or COPD','acute':'other infections','environment':'environment'}
P10=[('Fig10b','Azithromycin MIC (log2 mg/l) of isolates with five copies in mtrC and of their closest relatives, by origin',sh(pt[['o','own','rel']],o='origin',own='log2_mic_five_copies',rel='log2_mic_relatives')),
('Fig10c','Isolates with five copies in mtrC by site of infection',sh(SITE,set_='set',sum='five_copies',count='isolates')),
('Fig10d','Independent losses and gains of one copy at dinucleotide repeats of N. gonorrhoeae',sh(SN[SN.k==2][['s','gene','u','nm','short','long']],s='position',u='unit',nm='usual_copies',short='losses',long='gains')),
('Fig10e','P. aeruginosa isolates with four guanines in the mucA tract, by source',sh(SRCB.assign(group=SRCB.group.map(gn)),group='source',k='four_copies',n='isolates',expanded='six_or_more_copies')),
('Fig10f','Loss of repeat units and cystic fibrosis, 461 repeats',sh(PS[PS.change=='shorter'][['s','gene','u','n','genomes','all_or','n_or','y','c','p']],s='position',u='unit',n='copies_PAO1',genomes='genomes_with_loss',all_or='origins',n_or='origins_tested',y='share_cystic_fibrosis',c='share_in_relatives')),
('Fig10g','Independent losses and gains of one base at five-base G/C tracts of P. aeruginosa',sh(SP[(SP.cls=='GC')&(SP.nm==5)&(SP.major>.8)][['s','gene','u','major','short','long']],s='position',u='base',major='share_with_usual_length',short='losses',long='gains'))]
Bq=B.reset_index(); Bq=Bq[Bq.grp!='excluded']; Bq['grp']=Bq.grp.map(gn); SU=FD['stu'].copy(); SU.columns=['project','four_copies','isolates']
P21=[('SFig21a','MIC relative to closest relatives by change and drug',FS),('SFig21b','Isolates with seven or nine copies in farA by site of infection',sh(SITF,set_='set',sum='changed',count='isolates')),
('SFig21c','Odds ratio of a changed repeat, cervix against other sites, stratified by study',pd.concat([SOR.assign(gene='mtrC'),SOF.assign(gene='farA')]).rename(columns=dict(a='cervix_changed',b='cervix_unchanged',c='other_changed',d='other_unchanged',OR='odds_ratio'))),
('SFig21d','Changed repeats and cervical infection against closest relatives of the same study',sh(NGS[['s','gene','u','n','all_or','n_or','y','c','p']],s='position',u='unit',n='copies_FA1090',all_or='origins',n_or='origins_tested',y='share_cervix',c='share_in_relatives')),
('SFig21e','Isolates with four copies in mucA and their closest relatives',sh(MC.replace({'contrast':{'chronic nonCF vs acute/env':'bronchiectasis or COPD, cystic fibrosis removed'}}),all_or='origins',n_or='origins_tested',y='share',c='share_in_relatives')),
('SFig21f','Genomes with ten or more changed G/C tracts among those with a close relative',sh(Bq,grp='source',sum='ten_or_more',count='genomes')),('SFig21g','Four copies in mucA by study, cystic fibrosis isolates',SU)]


# ---- Write source data and the new data file
sw=lambda L:[(a,(c if isinstance(b,str) else b),(b if isinstance(b,str) else c)) for a,b,c in L]
X=pd.ExcelFile(W0+'/.cache/Source_Data_prev4.xlsx'); con=X.parse('Contents',header=2); cm=dict(zip(con.iloc[:,0],con.iloc[:,1])); T_=[(n,X.parse(n,keep_default_na=False,na_values=['']),cm[n]) for n in X.sheet_names if n!='Contents']; T_=[x for x in T_ if not x[0].startswith(('Fig10','SFig21'))]
k9=max(i for i,x in enumerate(T_) if x[0].startswith('Fig9')); T_=T_[:k9+1]+sw(P10)+T_[k9+1:]+sw(P21); write(SDX,'Source Data. One sheet per figure panel; species values for Fig. 2a are in Supplementary Data 3.',T_)
isoN=pd.DataFrame(dict(assembly=ids,biosample=mi.biosample_acc.values,project=mi.bioproject_acc.values,site=mi.site.values,country=mi.geo_loc_name.astype(str).str.split(':').str[0].values,in_site_test=new2,mtrC_GC_copies=np.where(OK[:,11624],O[:,11624]/2,np.nan),farA_T_copies=np.where(OK[:,8798],O[:,8798].astype(float),np.nan)))
isoP=pd.DataFrame(dict(assembly=idp,biosample=mp.biosample_acc.values,project=mp.bioproject_acc.values,source=pd.Series(grp).map({**gn,'excluded':'not assigned'}).values,mucA_G_copies=np.where(OKp[:,jm],Op[:,jm].astype(float),np.nan),other_GC_tracts_changed=diff_,distance_to_closest=dn.astype(float).round(5)))
isoM=pd.concat([SS[['Reference','Origin']].assign(set='Global',mtrC_GC_copies=SS.gc,mtrC_state=SS.MtrC,farA_T_copies=SS.t8,farA_state=SS.FarA),VJ[['Reference','Origin']].assign(set='Australia',mtrC_GC_copies=VJ.gc,mtrC_state=VJ.MtrC,farA_T_copies=VJ.t8,farA_state=VJ.FarA)]).rename_axis('isolate').reset_index(); isoM=isoM[isoM.Reference.notna()]
full=lambda S:S[['s','gene','u','k','nm','major','short','long']].rename(columns=dict(s='position',u='unit',k='unit_length',nm='usual_copies',major='share_with_usual_length',short='origins_of_loss',long='origins_of_gain'))
S16=[('MIC by origin','Mean log2 MIC of each origin and of its closest relatives, N. gonorrhoeae',BO.rename(columns=dict(o='origin',own='log2_mic',rel='log2_mic_relatives'))),('MIC summary','Fold change in MIC by change and drug',FS),('Site of infection','Odds ratios for the cervix, stratified by study',P21[2][2]),('Published isolates','Copy number read in the published N. gonorrhoeae sets',isoM),('N gonorrhoeae genomes','Copy number and site of infection in 6,164 public genomes',isoN),('N gonorrhoeae repeats','Independent losses and gains of one unit at every repeat',full(SN)),
('P aeruginosa genomes','Copy number in mucA and source of 11,464 public genomes',isoP),('P aeruginosa repeats','Independent losses and gains of one unit at every repeat',full(SP)),('P aeruginosa scan','Changes, losses and gains at each repeat against cystic fibrosis',PS[['s','gene','u','k','n','change','genomes','all_or','n_or','y','c','diff','lo','hi','p']].rename(columns=dict(s='position',u='unit',k='unit_length',n='copies_PAO1',all_or='origins',n_or='origins_tested',y='share_cystic_fibrosis',c='share_in_relatives',lo='low',hi='high')))]
write(sd+'Supplementary_Data_16_clinical_contractions.xlsx','Supplementary Data 16. Repeat contractions in Neisseria gonorrhoeae and Pseudomonas aeruginosa.',sw(S16))
a=pd.ExcelFile(W0+'/.cache/Source_Data_prev4.xlsx'); b=pd.ExcelFile(SDX); bad=[n for n in a.sheet_names[1:] if not a.parse(n).equals(b.parse(n))]; print('sheets',len(b.sheet_names)-1,'changed old sheets',bad)
print([(x,len(c)) for x,b_,c in S16],isoM['set'].value_counts().to_dict(),os.path.getsize(sd+'Supplementary_Data_16_clinical_contractions.xlsx')/1e6)

# ---- Check copy numbers again by a separate route
s=open(MS+'/si_new.py').read(); s=rp(s,'stratified by study. *, without one Canadian collection','stratified by study. Rows marked with an asterisk leave out one Canadian collection'); open(MS+'/si_new.py','w').write(s)
r=subprocess.run(['python3','-I',MS+'/assemble.py'],capture_output=True,text=True); print(r.stderr[-300:]); r=subprocess.run([sys.executable,MS+'/docs.py'],capture_output=True,text=True); print(r.stdout[:34],r.stderr[-300:])
# independent check: read the genes again from downloaded assemblies by plain string search and translation
JP={l.split('\t')[0]:l.split('\t')[1:] for f in('pa','ng') for l in open(f'{CL}/{f}_jobs.tsv').read().split('\n') if l}
def getfa(a):
    for u in JP[a]*2:
        try: x=gzip.decompress(ur.urlopen(u,timeout=40).read()).decode(); return ''.join('N'+re.sub(r'\s','',q.split('\n',1)[1]).upper() for q in x.split('>')[1:])
        except Exception as e: pass
def chk(a,lf,rf,unit):
    g=getfa(a)
    if g is None: return None
    for h in (g,rc(g)):
        q=re.findall(lf+'((?:'+unit+')+)'+rf,h)
        if q: return len(q[0])//len(unit)
    return -1
r0=np.random.default_rng(11); lp=Lp.loc[jm]; ln=Lg.loc[11624]
mf=(rp_[832338-12:832338],rp_[832343:832353]); nfk=(rn[1327196-12:1327196],rn[1327208:1327218]); res=[]
for a in list(r0.choice(np.array(idp)[G4_],8,replace=False))+list(r0.choice(np.array(idp)[W5],6,replace=False)): res.append((a,int(Op[idp.index(a),jm]),chk(a,mf[0],mf[1],'G')))
for a in list(r0.choice(np.array(ids)[O[:,11624]==10],8,replace=False))+list(r0.choice(np.array(ids)[O[:,11624]==12],6,replace=False)): res.append((a,int(O[ids.index(a),11624]//2),chk(a,nfk[0],nfk[1],'GC')))
print(res); print('agree',sum(x[1]==x[2] for x in res),'of',len(res),'failed',sum(x[2] is None for x in res))
x=pd.read_excel(sd+'Supplementary_Data_16_clinical_contractions.xlsx',sheet_name='P aeruginosa genomes'); print(x.groupby('source').mucA_G_copies.agg(lambda v:((v==4).sum(),v.notna().sum())).to_dict())
