"""Six further pathogens: choice and reading of genomes, tests against invasive disease and susceptibility, ompK36, adeN and acrR (Fig. 8, Supplementary Fig. 29)

Original analysis cells in the order they were run. Early cells look at a part of the genomes, and some led nowhere (B. pertussis, S. aureus against susceptibility).
The final numbers come from 35_further_pathogens_results.py, a complete program that runs on the packaged files.
"""

# ---- List species with clinical metadata at NCBI Pathogen Detection

import os,sys,re,json,time,glob,pickle,shutil,subprocess,collections,urllib.request,gzip,io
import numpy as np,pandas as pd
from scipy import stats
W0=os.environ['CS_WORKDIR']; N=W0+'/.cache/ncbi'; CL=W0+'/.cache/clin'; HH=W0+'/.cache/health'; os.makedirs(HH,exist_ok=True)
def get(u,t=90,k=3):
    for i in range(k):
        try: return urllib.request.urlopen(u,timeout=t).read()
        except Exception as e: err=e; time.sleep(1+i)
    return b''
b=get('https://ftp.ncbi.nlm.nih.gov/pathogen/Results/').decode(); T=re.findall(r'href="([A-Z][^"/]*)/"',b); print(len(T),T)
print(os.listdir(CL),os.path.exists(N+'/src/clinscan.so'))
def size(o):
    b=get(f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{o}/latest_snps/Metadata/').decode(); return re.findall(r'href="(PDG[^"]*metadata.tsv)"[^>]*>.*?</a>\s*([\d-]+ [\d:]+)\s*([\d.]+[KMG]?)',b)
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(8) as ex: SZ=dict(zip(T,ex.map(size,T)))
for k,v in SZ.items(): print(k,v)

# ---- Print the size of each metadata table

for k,v in SZ.items():
    if v and v[0][2][-1] in 'MG' : print(k,v[0])

# ---- Fetch clinical metadata for ten pathogens and tabulate outcomes

import csv
KEEP=['asm_acc','AST_phenotypes','isolation_source','epi_type','host','host_disease','collection_date','geo_loc_name','bioproject_acc','biosample_acc','strain','scientific_name','serovar','Run','target_acc','PDS_acc','AMR_genotypes','source_type']
def meta(o,maxmb=900):
    f=f'{HH}/{o}_meta.pkl'
    if os.path.exists(f): return pd.read_pickle(f)
    v=SZ[o][0][0]; u=f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{o}/latest_snps/Metadata/{v}'
    r=urllib.request.urlopen(u,timeout=200); it=(l.decode('utf-8','replace').rstrip('\n').split('\t') for l in r); h=next(it); h=[x.lstrip('#') for x in h]; ix=[h.index(k) for k in KEEP if k in h]; hk=[h[i] for i in ix]; rows=[]; ia=h.index('asm_acc')
    for c in it:
        if len(c)<=max(ix) or c[ia] in ('NULL',''): continue
        rows.append([None if c[i]=='NULL' else c[i] for i in ix])
    d=pd.DataFrame(rows,columns=hk).drop_duplicates('asm_acc').reset_index(drop=True); d['version']=v; d.to_pickle(f); return d
SP=['Haemophilus_influenzae','Neisseria_meningitidis','Acinetobacter','Streptococcus_pneumoniae','Streptococcus_agalactiae','Enterococcus_faecium','Staphylococcus_aureus','Klebsiella','Campylobacter','Clostridioides_difficile']
t=time.time(); M={}
with ThreadPoolExecutor(5) as ex:
    fu={o:ex.submit(meta,o) for o in SP}
    for o,q in fu.items():
        try: M[o]=q.result(); print(o,M[o].shape,round(time.time()-t))
        except Exception as e: print(o,repr(e)[:200])
for o,d in M.items():
    a=collections.Counter()
    for s in d.AST_phenotypes.dropna(): a.update((x.split('=')[0],x.split('=')[1]) for x in s.strip('"').split(',') if '=' in x)
    print('==',o,'AST',d.AST_phenotypes.notna().sum()); ag=collections.defaultdict(dict); [ag[k[0]].__setitem__(k[1],v) for k,v in a.items()]; print({k:v for k,v in sorted(ag.items(),key=lambda z:-sum(z[1].values()))[:22]})
    print(d.isolation_source.str.lower().value_counts().head(28).to_dict())

# ---- Fetch six reference genomes and list their repeats

for p in ('/tmp/sm','/tmp/pkg','/tmp/sub','/tmp/gs',W0+'/.cache/kit3/redrawn',W0+'/.cache/kit3/scripts_old',W0+'/.cache/look'): shutil.rmtree(p,ignore_errors=True)
print(shutil.disk_usage('/').free/1e9)
CFG={'nm':('Neisseria_meningitidis','GCF/000/008/805/GCF_000008805.1_ASM880v1',.0008),'hi':('Haemophilus_influenzae','GCF/000/027/305/GCF_000027305.1_ASM2730v1',.0009),
'ab':('Acinetobacter_baumannii','GCF/000/018/445/GCF_000018445.1_ASM1844v1',.0004),'kp':('Klebsiella_pneumoniae','GCF/000/240/185/GCF_000240185.1_ASM24018v2',.0003),
'sa':('Staphylococcus_aureus','GCF/000/013/425/GCF_000013425.1_ASM1342v1',.0006),'sp':('Streptococcus_pneumoniae','GCF/000/006/885/GCF_000006885.1_ASM688v1',.0008)}
for a,(o,r,_) in CFG.items():
    for e in ('fna','gff'):
        f=f'{HH}/{a}_ref.{e}.gz'
        if not os.path.exists(f):
            b=get('https://ftp.ncbi.nlm.nih.gov/genomes/all/'+r+'/'+r.split('/')[-1]+f'_genomic.{e}.gz'); open(f,'wb').write(b)
    s=gzip.open(f'{HH}/{a}_ref.fna.gz','rt').read(); print(a,s.split('\n')[0],len(s))
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
def refload(a):
    s=''.join(gzip.open(f'{HH}/{a}_ref.fna.gz','rt').read().split('>')[1].split('\n')[1:]).upper(); G=[];pr={}; ch=None
    for l in gzip.open(f'{HH}/{a}_ref.gff.gz','rt'):
        if l[0]=='#': continue
        c=l.rstrip().split('\t'); ch=ch or c[0]
        if c[0]!=ch: continue
        at=dict(x.split('=',1) for x in c[8].split(';') if '=' in x)
        if c[2] in('gene','pseudogene'): G.append((int(c[3]),int(c[4]),c[6],at.get('locus_tag'),at.get('gene') or at.get('locus_tag'),at.get('old_locus_tag')))
        elif c[2]=='CDS': pr[at.get('locus_tag')]=at.get('product')
    G=pd.DataFrame(G,columns='s e st tag gene old'.split()); G['prod']=G.tag.map(pr); return s,G
def loci_of(S):
    cnt=collections.Counter(S[i:i+16] for i in range(len(S)-15)); R_=rc(S); cnt.update(R_[i:i+16] for i in range(len(R_)-15)); out=[]
    for k in range(1,10):
        mn=5 if k==1 else 4 if k==2 else 3; pe=-1
        for m in re.finditer(r'(?=(([ACGT]{%d})\2{%d,}))'%(k,mn-1),S):
            s,u=m.start(),m[2]; L=len(m[1])
            if any(k%j==0 and u==u[:j]*(k//j) for j in range(1,k)) or s<pe-k+1: continue
            e=s+L; pe=e+0
            if s<16 or e+10>len(S): continue
            lf=S[s-16:s]
            if cnt[lf]!=1: continue
            out.append((s,e,k,u,L//k,lf,S[e:e+10]))
    return pd.DataFrame(out,columns='s e k u n lf rf'.split())
REFS={}
for a in CFG:
    S,G=refload(a); L=loci_of(S).drop_duplicates('lf').reset_index(drop=True); REFS[a]=(S,G,L); L.to_pickle(f'{HH}/{a}_L.pkl'); G.to_pickle(f'{HH}/{a}_G.pkl')
    pickle.dump([tuple(x) for x in L[['lf','u','rf']].values],open(f'{HH}/{a}_loci.pkl','wb')); print(a,len(S),len(G),len(L),L.k.value_counts().to_dict())

# ---- Adapt the reader and group isolates by site of isolation

s=open('/work/str-prokaryotes/src/clinscan.py').read()
s=s.replace("# stream assemblies from the European Nucleotide Archive or NCBI, read the length of every reference repeat and keep a k-mer sketch","# as clinscan.py, but each genome is appended to the result file in compressed form, so that a run can stop and go on")
i=s.index("f=f'{CL}/{tag}_scan.pkl'"); s=s[:i]+"f=f'{CL}/{tag}_scan.bin'\n"+s[s.index("bad=[]; t0"):]
s=s.replace("bad=[]; t0","""def records(f):
    # name, compressed repeat lengths, sketch, bases
    if not os.path.exists(f): return
    with open(f,'rb') as h:
        while True:
            try: yield pickle.load(h)
            except (EOFError,pickle.UnpicklingError): return
have={r[0] for r in records(f)}; H=open(f,'ab'); bad=[]; t0""",1)
s=s.replace("with lock: D[a]=(out,np.unique(sk[:ns]),bp.value); nb[0]+=len(b)","rec=pickle.dumps((a,zlib.compress(out.tobytes(),6),np.unique(sk[:ns]).tobytes(),bp.value))\n        with lock: H.write(rec); H.flush(); nb[0]+=len(b); have.add(a)")
i=s.index('def save():'); k=s.index('todo='); s=s[:i]+s[k:]; s=s.replace('not in D]','not in have]').replace('; last=time.time()\n','\n').replace("        if time.time()-last>120: save(); last=time.time()\n",'').replace("save(); print('DONE',len(D)","print('DONE',len(have)")
open(N+'/src/healthscan.py','w').write(s); print(s[-1700:])
def site(o,t):
    t=str(t).lower()
    if re.search(r'not blood|not_blood|environ|surface|sewage|wastewater|food|chicken|cattle|bovine|milk|swine|pig',t): return None
    inv=re.search(r'blood|\bcsf\b|cerebro|invasive|sterile|mening|synov|joint|pleural|bacter[ae]*mi|septic|sepsis|peritone',t)
    car=re.search(r'carri|nasoph|orophar|pharyn|throat|\bnp\b|nares|nasal|nose|adenoid|upper resp',t)
    if car and not inv: return 'carriage'
    if inv and not re.search(r'non-?invasive',t): return 'invasive'
    if re.search(r'\bear\b|otitis|otor',t): return 'ear'
    if re.search(r'cystic fib',t): return 'CF'
    if re.search(r'sputum|lung|lavage|\bbal\b|bronch|lower resp|airway|trach',t): return 'lower airway'
    if re.search(r'wound|abscess|skin|tissue|pus|bone|osteo',t): return 'skin and tissue'
    if re.search(r'\beye|conjunc',t): return 'eye'
    if re.search(r'urethr|cervi|vagin|genital|urin',t): return 'urogenital'
    return None
META={'nm':M['Neisseria_meningitidis'],'hi':M['Haemophilus_influenzae'],'ab':M['Acinetobacter'],'kp':M['Klebsiella'],'sa':M['Staphylococcus_aureus'],'sp':M['Streptococcus_pneumoniae']}
for a,d in META.items():
    d['site']=[site(a,x) for x in d.isolation_source.fillna('')]; d['ast']=d.AST_phenotypes.notna(); h=d.host.fillna('').str.lower(); d['human']=~h.str.contains('bos|sus|gallus|mus|canis|felis|equus|capra|ovis|camel|macaca|rattus|cow|pig|chick|dog|cat|horse'); print(a,CFG[a][0],d.scientific_name.value_counts().head(4).to_dict()); print(pd.crosstab(d.site.fillna('-'),d.ast).T.to_string())
    print(d[d.site.isin(['invasive','carriage'])].groupby('bioproject_acc').site.value_counts().unstack(fill_value=0).assign(m=lambda x:x.min(1)).sort_values('m',ascending=False).head(8).to_string())

# ---- Choose isolates and start reading the genomes

f=N+'/src/healthscan.py'; s=open(f).read(); s=re.sub(r"\n +if time\.time\(\)-last>120: save\(\)",'',s); open(f,'w').write(s); shutil.copy(f,HH+'/healthscan.py')
def asmpaths(sp,ids):
    f_=f'{HH}/{sp}_asm.pkl'; want=set(ids); o={}
    r=urllib.request.urlopen(f'https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/{sp}/assembly_summary.txt',timeout=200); h=None
    for l in r:
        c=l.decode('utf-8','replace').rstrip('\n').split('\t')
        if c[0].startswith('#'): h=[x.lstrip('# ') for x in c]; ia,iw,ip=[h.index(x) if x in h else None for x in ('assembly_accession','wgs_master','ftp_path')]; continue
        if c[0] in want: o[c[0]]=(c[iw],c[ip])
    return o
def urls(w,p):
    o=[]; m=re.match(r'([A-Z]{4,6})0+\.(\d+)$',str(w))
    if m: o.append(f'https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/{m[1][:3].lower()}/{m[1]}{int(m[2]):02d}.fasta.gz')
    if str(p).startswith('http'): p=p.rstrip('/'); o.append(p+'/'+p.split('/')[-1]+'_genomic.fna.gz')
    return o
rng=np.random.default_rng(7)
def cap(d,n):  # at most n per project and site
    return d.sample(frac=1,random_state=1).groupby(['bioproject_acc','site'],dropna=False).head(n)
PICK={}
d=META['nm']; PICK['nm']=d[d.site.isin(['invasive','carriage'])].asm_acc
d=META['hi']; PICK['hi']=d[d.site.isin(['invasive','carriage','lower airway','ear','CF'])].asm_acc
d=META['ab']; PICK['ab']=d[d.ast].asm_acc
d=META['kp']; PICK['kp']=d[d.ast&d.scientific_name.str.contains('Klebsiella pneumoniae')].asm_acc
for a,n in (('sa',500),('sp',700)):
    d=META[a]; e=d[d.site.isin(['invasive','carriage'])&d.human]; t=e.groupby('bioproject_acc').site.value_counts().unstack(fill_value=0).min(axis=1); e=cap(e[e.bioproject_acc.isin(t[t>=5].index)],n)
    print(a,(t>=5).sum(),e.site.value_counts().to_dict()); PICK[a]=pd.concat([d[d.ast].asm_acc,e.asm_acc]).drop_duplicates()
def mk(a):
    o=asmpaths(CFG[a][0],PICK[a]); L_=['\t'.join([i]+urls(*o[i])) for i in PICK[a] if i in o and urls(*o[i])]; L_=[L_[j] for j in rng.permutation(len(L_))]; open(f'{HH}/{a}_jobs.tsv','w').write('\n'.join(L_)+'\n'); return len(PICK[a]),len(L_)
for a in PICK: print(a,mk(a),flush=True)
run=lambda a,nt:f'python3 {N}/src/healthscan.py {HH} {a} {nt} {CFG[a][2]} > {HH}/{a}.log 2>&1'
for ch in ((('nm',16),('sp',16)),(('hi',12),('ab',16),('kp',16),('sa',16))): subprocess.Popen('; '.join(run(a,n) for a,n in ch),shell=True,start_new_session=True)
time.sleep(40); print(subprocess.run(f'tail -n2 {HH}/*.log',shell=True,capture_output=True,text=True).stdout)

# ---- Drop repeats beside ambiguous bases and start three more species

for a in ('hi','ab','kp','sp'):
    S,G,L=REFS[a]; ok=L.lf.str.fullmatch('[ACGT]+')&L.rf.str.fullmatch('[ACGT]+'); L=L[ok].reset_index(drop=True); REFS[a]=(S,G,L); L.to_pickle(f'{HH}/{a}_L.pkl'); pickle.dump([tuple(x) for x in L[['lf','u','rf']].values],open(f'{HH}/{a}_loci.pkl','wb')); print(a,(~ok).sum())
subprocess.Popen('; '.join(run(a,n) for a,n in (('hi',16),('ab',16),('kp',16))),shell=True,start_new_session=True)
pickle.dump({a:d[['asm_acc','site','ast','human','isolation_source','bioproject_acc','biosample_acc','AST_phenotypes','collection_date','geo_loc_name','host_disease','scientific_name','version','serovar']] for a,d in META.items()},open(HH+'/meta6.pkl','wb'))
del M; import gc; gc.collect()
time.sleep(12); print(subprocess.run(f'tail -n1 {HH}/*.log; ps aux|grep healthscan|grep -v grep|wc -l',shell=True,capture_output=True,text=True).stdout)

# ---- Define the tests and take a first look at the meningococcal repeats

import zlib
from scipy import sparse
from scipy.sparse.csgraph import connected_components
def load(a):
    nl=len(REFS[a][2]); ids=[];O=[];SK=[];B=[];seen=set()
    with open(f'{HH}/{a}_scan.bin','rb') as h:
        while True:
            try: r=pickle.load(h)
            except Exception: break
            if r[0] in seen: continue
            seen.add(r[0]); ids.append(r[0]); O.append(np.frombuffer(zlib.decompress(r[1]),np.uint8)); SK.append(np.frombuffer(r[2],np.uint32)); B.append(r[3])
    return ids,np.array(O),SK,np.array(B)
def knn(SK,K=40,fmin=.003):
    u,c=np.unique(np.concatenate(SK),return_counts=True); n=len(SK); keep=u[(c>=max(3,fmin*n))&(c<=n-3)]; X=np.zeros((n,len(keep)),np.float32)
    for r,s in enumerate(SK):
        p=np.searchsorted(keep,s); p[p==len(keep)]=0; X[r,p[keep[p]==s]]=1
    sz=X.sum(1); idx=np.zeros((n,K),np.int32); dist=np.zeros((n,K),np.float32)
    for a in range(0,n,1000):
        G=X[a:a+1000]@X.T; J=1-G/np.maximum(sz[a:a+1000,None]+sz[None]-G,1); J[np.arange(len(J)),np.arange(a,a+len(J))]=9
        q=np.argpartition(J,K,1)[:,:K]; w=np.take_along_axis(J,q,1); o=np.argsort(w,1); idx[a:a+1000]=np.take_along_axis(q,o,1); dist[a:a+1000]=np.take_along_axis(w,o,1)
    return idx,dist,len(keep)
def comps(ch,NB,k=5):
    I=np.where(ch)[0]; 
    if not len(I): return I,np.zeros(0,int)
    nb=NB[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I))
    return I,connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False)[1]
def matched(ch,ref,y,use,NB,st=None,m=5,k=5):
    I,g=comps(ch,NB,k); r=[]
    for i,o in zip(I,g):
        if not use[i]: continue
        c=NB[i]; q=ref[c]&use[c]
        if st is not None: q&=(st[c]==st[i])
        c=c[q][:m]
        if len(c): r.append((o,y[i],y[c].mean()))
    if not r: return dict(n=0,z=np.nan,p=np.nan)
    f=pd.DataFrame(r,columns=['o','y','c']).groupby('o').mean(); d=f.y-f.c; n=len(d); se=d.std(ddof=1)/n**.5 if n>1 else np.nan; z=d.mean()/se if se else 0
    return dict(n=n,total=len(set(g)),y=f.y.mean(),c=f.c.mean(),diff=d.mean(),lo=d.mean()-1.96*se,hi=d.mean()+1.96*se,z=z,p=2*stats.norm.sf(abs(z)))
def usual(O):
    u=np.zeros(O.shape[1],int); sh=np.zeros(O.shape[1]); ok=np.zeros(O.shape[1])
    for j in range(O.shape[1]):
        w=O[:,j]; b=np.bincount(w[w<250],minlength=250); u[j]=b.argmax(); t=b.sum(); ok[j]=t/len(w); sh[j]=1-b.max()/t if t else 0
    return u,sh,ok
def annot(a):
    S,G,L=REFS[a]; st=G.s.values; out=[]
    for s,e in zip(L.s,L.e):
        j=np.searchsorted(st,s+1,'right')-1; hit=None
        for q in (j,j-1):
            if q>=0 and G.e.values[q]>=s+1: hit=q; break
        if hit is not None: out.append((G.gene[hit],G.tag[hit],G['prod'][hit],'in'))
        else:
            c=[]
            if j>=0: c.append((s+1-G.e.values[j],j))
            if j+1<len(G): c.append((G.s.values[j+1]-e,j+1))
            q=min(c)[1]; pr='up' if (G.st[q]=='+')==(G.s.values[q]>s) else 'down'; out.append((G.gene[q],G.tag[q],G['prod'][q],f'{pr} {min(c)[0]}'))
    return pd.concat([L.reset_index(drop=True),pd.DataFrame(out,columns='gene tag product where'.split())],axis=1)
ANN={a:annot(a) for a in REFS}
ids,O,SK,B=load('nm'); print(len(ids)); u,sh,ok=usual(O); A_nm=ANN['nm'].assign(usual=u/ANN['nm'].k,var=sh,ok=ok); v=A_nm[(A_nm.ok>.5)&(A_nm['var']>.03)]; print(len(v)); print(v.sort_values('var',ascending=False)['k u n usual var ok gene product where'.split()].head(45).to_string())
print(subprocess.run(f'tail -qn1 {HH}/*.log',shell=True,capture_output=True,text=True).stdout)

# ---- Tabulate Klebsiella porin mutations and count whooping cough genomes with dates

K=META['kp']; g=K.AMR_genotypes.fillna(''); pt=collections.Counter()
for s in g: pt.update(x.split('=')[0] for x in s.strip('"').split(',') if 'POINT' in x or 'ompK' in x or 'mgrB' in x or 'fs' in x)
print(len(K),pt.most_common(45))
b=get("https://www.ebi.ac.uk/ena/portal/api/search?result=assembly&query=tax_eq(520)&fields=accession,sample_accession,strain,study_accession,wgs_set,assembly_level&format=tsv&limit=0"); print(b[:400],b.count(b'\n'))
b2=get("https://www.ebi.ac.uk/ena/portal/api/search?result=sample&query=tax_eq(520)&fields=sample_accession,collection_date,country,host,isolation_source,description,strain&format=tsv&limit=0",t=150); print(b2[:600],b2.count(b'\n')); open(HH+'/bp_samples.tsv','wb').write(b2); open(HH+'/bp_asm.tsv','wb').write(b)

# ---- Look at the sequence around the porin mutations in the reference genome

S,G,L=REFS['kp']
def gene(a,name=None,tag=None):
    S,G,_=REFS[a]; r=G[(G.gene==name)|(G.tag==name)].iloc[0]; q=S[r.s-1:r.e]; return (q if r.st=='+' else rc(q)),r
cod=dict(zip([a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
tr=lambda s:''.join(cod.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
print(G[G['prod'].fillna('').str.contains('porin|OmpC|OmpF|OmpK',case=False)][['s','e','st','tag','gene','prod']].to_string())
for t in G[G['prod'].fillna('').str.contains('porin OmpC|porin OmpF|OmpK|phosphoporin',case=False)].tag:
    q,r=gene('kp',t); p=tr(q); i=p.find('PEFGG'); print(t,len(p),p[:60],i); 
    if i>0: print('  loop3',q[3*i-6:3*i+45],p[i-2:i+15])
    print('  runs',[(m.start(),m[0],p[m.start()//3-2:m.start()//3+5]) for m in re.finditer(r'(A{5,}|C{5,}|G{5,}|T{5,})',q)][:15]); 
    for a_,fr in (('E42',42),('N29',29),('R60',60)): print('  ',a_,q[3*(fr-1)-9:3*fr+12],p[fr-4:fr+4])

# ---- Porin mutations against carbapenemases and susceptibility in Klebsiella

K=META['kp']; K=K[K.scientific_name.str.contains('Klebsiella pneumoniae')].copy(); g=K.AMR_genotypes.fillna('')
def has(rx): return g.str.contains(rx,regex=True)
K['GD']=has('ompK36_D135DGD'); K['TD']=has('ompK36_T136TDT'); K['D']=has('ompK36_D135DD'); K['n29']=has('ompK35_N29TfsTer34'); K['e42']=has('ompK35_E42RfsTer47'); K['ompK35any']=has('ompK35_[A-Z0-9]*(?:fs|Ter)'); K['ompK36other']=has(r'ompK36_[A-Z0-9]*(?:fs|Ter)|ompK36=(?:PARTIAL|MIS)')
K['KPC']=has('blaKPC'); K['NDM']=has('blaNDM'); K['OXA48']=has(r'blaOXA-(?:48|181|232|162|244|204)\b'); K['IMPVIM']=has('blaIMP|blaVIM'); K['CTXM']=has('blaCTX-M')
K['carb']=np.select([K.KPC&~K.NDM&~K.OXA48&~K.IMPVIM,K.NDM&~K.KPC&~K.OXA48,K.OXA48&~K.KPC&~K.NDM&~K.IMPVIM,~(K.KPC|K.NDM|K.OXA48|K.IMPVIM)],['KPC','NDM','OXA-48','none'],'several')
print(len(K),K[['GD','TD','D','n29','e42','ompK35any']].sum().to_dict()); print(pd.crosstab(K.carb,[K.GD]).to_string()); print(pd.crosstab(K.carb,[K.n29]).to_string())
c=K.PDS_acc.fillna('-'); print('clusters',c.nunique(),{x:K[K[x]].PDS_acc.nunique() for x in ('GD','TD','D','n29','e42')})
def mixed(x):
    t=K[K.PDS_acc.notna()].groupby('PDS_acc')[x].agg(['sum','size']); return ((t['sum']>0)&(t['sum']<t['size'])).sum(),(t['sum']==t['size']).sum()
print({x:mixed(x) for x in ('GD','TD','D','n29')})
def ast(s):
    o={}
    for x in str(s).strip('"').split(','):
        if '=' in x: a,b=x.split('=')[:2]; o[a]=b
    return o
KA=K[K.ast].copy(); AS=pd.DataFrame([ast(s) for s in KA.AST_phenotypes],index=KA.index); print(AS.notna().sum().sort_values(ascending=False).head(45).to_dict())
KA['pore']=np.where(KA.GD,'GD',np.where(KA.TD|KA.D,'TD or D','no insertion'))
for d in ('meropenem','imipenem','ertapenem','ceftazidime-avibactam','meropenem-vaborbactam','doripenem','cefepime'):
    if d in AS: x=AS[d]; m=x.isin(['S','I','R','SDD','DD','NS']); print(d); print(pd.crosstab([KA.carb[m],KA.pore[m]],x[m]).to_string())

# ---- Add cluster numbers, then porin mutations against susceptibility

v=SZ['Klebsiella'][0][0].replace('.metadata.tsv',''); u='https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/latest_snps/'
b=get(u+'Clusters/').decode(); fl=re.findall(r'href="([^"?/][^"]*)"',b); print(fl)
cl=[x for x in fl if 'cluster_list' in x][0]; r=urllib.request.urlopen(u+'Clusters/'+cl,timeout=200); h=next(r).decode().rstrip('\n').split('\t'); print(h); ia,ip=h.index('gencoll_acc') if 'gencoll_acc' in h else h.index('asm_acc'),h.index('PDS_acc'); PD_={}
for l in r:
    c=l.decode().rstrip('\n').split('\t'); PD_[c[ia]]=c[ip]
K['PDS']=K.asm_acc.map(PD_); print(len(PD_),K.PDS.notna().sum()); print({x:K[K[x]].PDS.nunique() for x in ('GD','TD','D','n29','e42')})
def mixed(x):
    t=K[K.PDS.notna()].groupby('PDS')[x].agg(['sum','size']); return ((t['sum']>0)&(t['sum']<t['size'])).sum(),(t['sum']==t['size']).sum()
print({x:mixed(x) for x in ('GD','TD','D','n29')})
def ast(s):
    o={}
    for x in str(s).strip('"').split(','):
        if '=' in x: a,b=x.split('=')[:2]; o[a]=b
    return o
KA=K[K.ast].copy(); AS=pd.DataFrame([ast(s) for s in KA.AST_phenotypes],index=KA.index); print(AS.notna().sum().sort_values(ascending=False).head(45).to_dict())
KA['pore']=np.where(KA.GD,'GD',np.where(KA.TD|KA.D,'TD or D','no insertion'))
for d in ('meropenem','imipenem','ertapenem','ceftazidime-avibactam','meropenem-vaborbactam','cefepime'):
    if d in AS: x=AS[d]; m=x.isin(['S','I','R','SDD','DD','NS']); print(d); print(pd.crosstab([KA.carb[m],KA.pore[m]],x[m]).to_string())
K.to_pickle(HH+'/K.pkl')

# ---- Queue one Klebsiella genome per cluster and all dated whooping cough genomes

f=N+'/src/healthscan.py'; s=open(f).read()
if 'GRAB' not in s:
    s=s.replace("def one(j):","""# optional patterns: file <tag>_grab.txt with name<TAB>regular expression, searched on both strands; the matches are kept
import re
GRAB=[(l.split('\\t')[0],re.compile(l.rstrip('\\n').split('\\t')[1].encode())) for l in open(f'{CL}/{tag}_grab.txt')] if os.path.exists(f'{CL}/{tag}_grab.txt') else []
TB=bytes.maketrans(b'ACGTacgt',b'TGCAtgca')
def grab(fa):
    if not GRAB: return []
    q=b'N'.join(x.partition(b'\\n')[2].replace(b'\\n',b'') for x in fa.split(b'>')[1:]).upper(); r=q[::-1].translate(TB)
    return [(n,m[0].decode()) for n,x in GRAB for t in (q,r) for m in x.finditer(t)]
def one(j):""").replace("bp.value))\n        with lock","bp.value,grab(fa)))\n        with lock"); open(f,'w').write(s)
print('GRAB' in s, 'grab(fa)))' in s)
rx='ompK\t.{45}CC[ACGT]GA[AG]TT[CT]GG[ACGT]GG[ACGT]GA[CT].{75}\n'
open(HH+'/kp_grab.txt','w').write(rx); open(HH+'/kq_grab.txt','w').write(rx)
CFG['kq']=CFG['kp']; REFS['kq']=REFS['kp']; ANN['kq']=ANN['kp']
for e in ('L.pkl','G.pkl','loci.pkl'): shutil.copy(f'{HH}/kp_{e}',f'{HH}/kq_{e}')
q=K[K.PDS.notna()].sample(frac=1,random_state=3); q['dup']=np.where(q.GD,'GD',np.where(q.TD|q.D,'TD/D','no')); q=q.drop_duplicates(['PDS','dup']); t=q.groupby('PDS').dup.nunique(); mx=set(t[t>1].index); a_=q[q.dup!='no']; b_=q[(q.dup=='no')&q.PDS.isin(mx)]; c_=q[(q.dup=='no')&~q.PDS.isin(mx)]; print(len(a_),len(b_),len(c_)); PICK['kq']=pd.concat([a_,b_,c_.sample(1700,random_state=4)]).asm_acc; PICK['kq']=PICK['kq'][~PICK['kq'].isin(set(PICK['kp']))]; print(mk('kq'))
# whooping cough
CFG['bp']=('Bordetella_pertussis','GCF/000/195/715/GCF_000195715.1_ASM19571v1',.0004)
for e in ('fna','gff'):
    r=CFG['bp'][1]; b=get('https://ftp.ncbi.nlm.nih.gov/genomes/all/'+r+'/'+r.split('/')[-1]+f'_genomic.{e}.gz'); open(f'{HH}/bp_ref.{e}.gz','wb').write(b)
S,G=refload('bp'); L=loci_of(S).drop_duplicates('lf'); L=L[L.lf.str.fullmatch('[ACGT]+')&L.rf.str.fullmatch('[ACGT]+')].reset_index(drop=True); REFS['bp']=(S,G,L); L.to_pickle(HH+'/bp_L.pkl'); G.to_pickle(HH+'/bp_G.pkl'); pickle.dump([tuple(x) for x in L[['lf','u','rf']].values],open(HH+'/bp_loci.pkl','wb')); print('bp',len(S),len(L),L.k.value_counts().to_dict())
o=[]; r=urllib.request.urlopen('https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/Bordetella_pertussis/assembly_summary.txt',timeout=200)
for l in r:
    c=l.decode('utf-8','replace').rstrip('\n').split('\t')
    if c[0].startswith('#'): h=[x.lstrip('# ') for x in c]; continue
    d=dict(zip(h,c)); o.append((d['assembly_accession'],d['biosample'],d['bioproject'],d['infraspecific_name'],d['wgs_master'],d['ftp_path'],d['assembly_level']))
BPA=pd.DataFrame(o,columns='asm_acc biosample bioproject strain wgs ftp level'.split()).drop_duplicates('asm_acc'); s_=pd.read_csv(HH+'/bp_samples.tsv',sep='\t',dtype=str).drop_duplicates('sample_accession').set_index('sample_accession'); BPA=BPA.join(s_[['collection_date','country','host']],on='biosample'); BPA['year']=pd.to_numeric(BPA.collection_date.str.extract(r'((?:19|20)\d\d)')[0]); print(len(BPA),BPA.year.notna().sum()); print((BPA.year//5*5).value_counts().sort_index().to_dict(),BPA.country.str.split(':').str[0].value_counts().head(15).to_dict()); BPA.to_pickle(HH+'/BPA.pkl')
L_=['\t'.join([r_.asm_acc]+urls(r_.wgs,r_.ftp)) for r_ in BPA.itertuples() if urls(r_.wgs,r_.ftp)]; open(HH+'/bp_jobs.tsv','w').write('\n'.join(L_)+'\n'); print(len(L_))
subprocess.Popen(f"while pgrep -f 'healthscan.py {HH} (hi|ab|kp) ' >/dev/null; do sleep 5; done; "+run('bp',16)+'; '+run('kq',16),shell=True,start_new_session=True)
print(subprocess.run(f'tail -qn1 {HH}/*.log',shell=True,capture_output=True,text=True).stdout)

# ---- First scan of repeats against invasive disease in three species

def mh(Ch,ok,case,ctl,st):
    sid=pd.factorize(st)[0]; use=case|ctl; S=sparse.csr_matrix((np.ones(use.sum()),(sid[use],np.where(use)[0])),shape=(sid.max()+1,len(st)))
    X=(Ch&ok).astype(np.float32); Y=(~Ch&ok).astype(np.float32); ca=case[:,None]; co=ctl[:,None]
    a=S@(X*ca); b=S@(Y*ca); c=S@(X*co); d=S@(Y*co); n=a+b+c+d
    with np.errstate(all='ignore'):
        n_=np.where(n>0,n,1); R=a*d/n_; Q0=b*c/n_; R1,S1=R.sum(0),Q0.sum(0); o=R1/S1; P=(a+d)/n_; Q=(b+c)/n_
        v=(P*R).sum(0)/(2*R1**2)+(P*Q0+Q*R).sum(0)/(2*R1*S1)+(Q*Q0).sum(0)/(2*S1**2); w=n>1
        E=np.where(w,(a+b)*(a+c)/n_,0).sum(0); V=np.where(w,(a+b)*(c+d)*(a+c)*(b+d)/(n_**2*np.maximum(n-1,1)),0).sum(0); z=(np.where(w,a,0).sum(0)-E)/np.sqrt(V)
    return pd.DataFrame(dict(a=a.sum(0),b=b.sum(0),c=c.sum(0),d=d.sum(0),OR=o,lo=np.exp(np.log(o)-1.96*v**.5),hi=np.exp(np.log(o)+1.96*v**.5),z=z,p=2*stats.norm.sf(abs(z))))
def tests_of(a,O,minch=20):
    u,sh,okr=usual(O); A=ANN[a]; T=[]
    for j in np.where((okr>.4)&(sh>0.002))[0]:
        w=O[:,j].astype(int); ok=w<250; k=A.k[j]
        for nm,ch in (('shorter',ok&(w<u[j])),('longer',ok&(w>u[j]))):
            if ch.sum()>=minch: T.append((j,nm,ch,ok))
        if A['where'][j]=='in' and k%3 and sh[j]>.05:
            for f in range(3):
                ch=ok&((w-u[j])%3==f)
                if minch<=ch.sum()<=ok.sum()-minch: T.append((j,f'frame {f}',ch,ok))
    return T,u,sh,okr
def sitescan(a,case,ctl,minor=12):
    ids,O,SK,B=load(a); m=META[a].set_index('asm_acc').loc[ids]; NB,ND,nk=knn(SK); cs=m.site.isin(case).values; co=m.site.isin(ctl).values; use=cs|co; y=cs.astype(float); st=pd.factorize(m.bioproject_acc.fillna('na'))[0]
    T,u,sh,okr=tests_of(a,O); Ch=np.column_stack([t[2] for t in T]); Ok=np.column_stack([t[3] for t in T]); R=mh(Ch,Ok,cs,co,st); r=[]
    for j,nm,ch,ok in T:
        x=matched(ch,ok&~ch,y,use,NB); x['j'],x['kind']=j,nm; r.append(x)
    r=pd.DataFrame(r); R=pd.concat([R.add_suffix('_s'),r],axis=1); A=ANN[a]; R=R.join(A[['s','u','k','n','gene','tag','product','where']],on='j'); R['usual']=u[R.j]/A.k.values[R.j]; print(a,len(ids),'case',cs.sum(),'ctl',co.sum(),'tests',len(R),'lambda strat',round(np.nanmedian(R.z_s**2)/.4549,2),'matched',round(np.nanmedian(R[R.n_>=20].z**2) /.4549 if 'n_' in R else np.nan,2))
    return R,dict(ids=ids,O=O,NB=NB,ND=ND,m=m)
def show(R,n=14,mn=15):
    # 'n' is both copies and number of origins: rename
    q=R.copy(); q.columns=[c for c in q.columns]; return q
_old=matched
def matched(*a,**k):
    x=_old(*a,**k); x['no']=x.pop('n'); return x
t=time.time(); RS={}; DT={}
for a,ca,co in (('nm',['invasive'],['carriage']),('hi',['invasive'],['carriage','ear','lower airway']),('sa',['invasive'],['carriage'])):
    RS[a],DT[a]=sitescan(a,ca,co); q=RS[a]; q2=q[q.no>=15]; print('lambda matched',round(np.nanmedian(q2.z**2)/.4549,2),round(time.time()-t))
    c='kind u usual gene product where a_s b_s c_s d_s OR_s p_s no y c z p'.split(); q=q.assign(product=q['product'].str[:38]); print('by matched'); print(q[q.no>=15].sort_values('p')[c].head(14).to_string()); print('by strat'); print(q.sort_values('p_s')[c].head(10).to_string())

# ---- Look for assemblies with too many base-count errors

def rare(a,O):
    u,sh,okr=usual(O); A=ANN[a]; m=(okr>.8)&(sh<.01)&(A.k.values==1); W=O[:,m]; ok=W<250; ch=ok&(W!=u[m][None]); return ch.sum(1)
for a in ('sa','nm','hi'):
    d=DT[a]; r=rare(a,d['O']); d['rare']=r; m=d['m'].assign(r=r); print(a,np.quantile(r,[.1,.5,.9,.95,.99]),(r>20).sum()); print(m[m.r>20].bioproject_acc.value_counts().head(8).to_dict()); print(m.groupby('bioproject_acc').r.agg(['size','median']).query('size>=20').sort_values('median',ascending=False).head(6).to_string())
a='sa'; d=DT[a]; ids=d['ids']; j=RS['sa'].query("gene=='SAOUHSC_01437'").j.iloc[0]; w=d['O'][:,j]; ch=(w<6); print(d['m'][ch].bioproject_acc.value_counts().head(5).to_dict(), d['rare'][ch][:20])

# ---- Repeats against drug susceptibility in Acinetobacter

def astscan(a,ids_sel=None,mindrug=150,minr=40):
    ids,O,SK,B=load(a); m=META[a].set_index('asm_acc').loc[ids]; NB,ND,nk=knn(SK); AS=pd.DataFrame([ast(s) if isinstance(s,str) else {} for s in m.AST_phenotypes],index=m.index); T,u,sh,okr=tests_of(a,O,minch=12); rr=rare(a,O); q=rr<=15; out=[]
    for d in AS.columns:
        y=AS[d].map({'R':1.,'NS':1.,'I':.5,'SDD':.5,'DD':.5,'S':0.}).values; use=~np.isnan(y)&q
        if use.sum()<mindrug or (y[use]==1).sum()<minr or (y[use]==0).sum()<minr: continue
        y=np.nan_to_num(y)
        for j,nm,ch,ok in T:
            if (ch&use).sum()<8: continue
            x=matched(ch&use,ok&~ch&use,y,use,NB); 
            if x['no']>=8: x.update(drug=d,j=j,kind=nm,nd=int(use.sum())); out.append(x)
    R=pd.DataFrame(out).join(ANN[a][['s','u','k','n','gene','tag','product','where']],on='j'); R['usual']=u[R.j]/ANN[a].k.values[R.j]; return R,dict(ids=ids,O=O,NB=NB,ND=ND,m=m,AS=AS,u=u,rare=rr)
t=time.time(); RS['ab'],DT['ab']=astscan('ab'); q=RS['ab']; print(len(DT['ab']['ids']),len(q),q.drug.value_counts().to_dict(),'lambda',np.nanmedian(q.z**2)/.4549,round(time.time()-t))
c='drug kind u usual gene product where no total y c z p'.split(); print(q.assign(product=q['product'].str[:40]).sort_values('p')[c].head(30).to_string())

# ---- Haemophilus repeats against site of infection, within studies

RS['hi'],DT['hi']=sitescan('hi',['invasive'],['carriage','ear','lower airway']); 
def samestudy(a,case,ctl,mn=12):
    d=DT[a]; m=d['m']; O=d['O']; NB=d['NB']; rr=rare(a,O); q=rr<=15; cs=m.site.isin(case).values; co=m.site.isin(ctl).values; use=(cs|co)&q; y=cs.astype(float); st=pd.factorize(m.bioproject_acc.fillna('na'))[0]; T,u,sh,okr=tests_of(a,O); out=[]
    for j,nm,ch,ok in T:
        for lab,s_ in (('all',None),('same study',st)):
            x=matched(ch,ok&~ch,y,use,NB,st=s_); x.update(j=j,kind=nm,mode=lab); out.append(x)
    R=pd.DataFrame(out).join(ANN[a][['s','u','k','n','gene','tag','product','where']],on='j'); R['usual']=u[R.j]/ANN[a].k.values[R.j]; return R
for a,ca,co in (('hi',['invasive'],['carriage','ear','lower airway']),('hi',['lower airway'],['carriage','ear','invasive'])):
    R=samestudy(a,ca,co); RS[a+ca[0]]=R
    for lab in ('all','same study'):
        q=R[(R['mode']==lab)&(R.no>=15)]; print(a,ca,lab,len(q),'lambda',round(np.nanmedian(q.z**2)/.4549,2)); print(q.assign(product=q['product'].str[:40]).sort_values('p')['kind u usual gene product where no total y c z p'.split()].head(12).to_string())

# ---- Rank gene repeats by independent frame changes in five species

def recur(a,extra=15):
    ids,O,SK,B=load(a); m=META.get(a,None); m=m.set_index('asm_acc').loc[ids] if m is not None else pd.DataFrame(index=ids)
    NB,ND,nk=knn(SK); u,sh,okr=usual(O); rr=rare(a,O); q=rr<=extra; A=ANN[a]; rows=[]
    for j in np.where((okr>.5)&(A['where'].values=='in')&(A.k.values%3!=0)&(sh<.35))[0]:
        w=O[:,j].astype(int); ok=(w<250)&q; sm=ok&(w<u[j])&((u[j]-w)%3!=0); lg=ok&(w>u[j])&((w-u[j])%3!=0)
        if sm.sum()+lg.sum()<3: continue
        rows.append((j,len(set(comps(sm,NB)[1])),len(set(comps(lg,NB)[1])),sm.sum(),lg.sum(),ok.sum()))
    R=pd.DataFrame(rows,columns='j loss gain nloss ngain n'.split()); R=R.join(A[['s','e','u','k','gene','tag','product']],on='j'); R['usual']=u[R.j]/A.k.values[R.j]; g=REFS[a][1].set_index('tag'); R['pos']=[(s-g.s[t])/(g.e[t]-g.s[t]) if g.st[t]=='+' else (g.e[t]-e)/(g.e[t]-g.s[t]) for s,e,t in zip(R.s,R.e,R.tag)]; R['tot']=R.loss+R.gain
    return R,dict(ids=ids,O=O,NB=NB,ND=ND,m=m,u=u,rare=rr)
RC={}
for a in ('ab','sa','nm','hi','kp'):
    t=time.time(); RC[a],DT[a+'_r']=recur(a); q=RC[a]; print('==',a,len(DT[a+'_r']['ids']),'repeats',len(q),'median',q.tot.median(),round(time.time()-t)); 
    cls=q.groupby([q.u.where(q.k>1,q.u.map({'G':'G/C','C':'G/C','A':'A/T','T':'A/T'})).where(q.k==1,'k'+q.k.astype(str)),'usual']).tot.agg(['size','median','max']); print(cls[cls['size']>=20].T.to_string())
    print(q[q.usual<=9].assign(product=q['product'].str[:55]).sort_values('tot',ascending=False)[['u','usual','gene','product','pos','loss','gain','nloss','ngain','n']].head(30).round(2).to_string())

# ---- Look at the adeN expansion against susceptibility

for a in ('sa','nm'):
    q=RC[a]; print('==',a,len(DT[a+'_r']['ids'])); print(q[q.usual<=9].assign(product=q['product'].str[:50]).sort_values('tot',ascending=False)[['u','usual','gene','product','pos','loss','gain','nloss','ngain','n']].head(26).round(2).to_string())
d=DT['ab_r']; r=RC['ab'].query("gene=='adeN'").iloc[0]; print(r.to_dict()); w=d['O'][:,r.j].astype(int); print(collections.Counter(w.tolist())); ch=w==7; ref=w==6; m=d['m']; print(m[ch].bioproject_acc.value_counts().head(8).to_dict(),m[ch].site.value_counts(dropna=False).to_dict(),m[ch].geo_loc_name.value_counts().head(8).to_dict()); print('rare',np.median(d['rare'][ch]),np.median(d['rare'][ref]))
ASb=pd.DataFrame([ast(s) for s in m.AST_phenotypes],index=m.index); I,g=comps(ch,d['NB']); print('origins',pd.Series(g).value_counts().to_dict())
for dr in ASb.columns[ASb.notna().sum()>100]:
    x=ASb[dr]; y=x.map({'R':1,'NS':1,'I':.5,'SDD':.5,'DD':.5,'S':0}); us=y.notna().values; z=matched(ch,ref,np.nan_to_num(y.values),us,d['NB']); print(f"{dr:32s} gain R {y[ch&us].mean():.2f} n {int((ch&us).sum())} | usual {y[ref&us].mean():.2f} n {int((ref&us).sum())} | origins {z['no']} {z.get('y',np.nan):.2f} v {z.get('c',np.nan):.2f} p {z['p']:.2g}")

# ---- Add one A. baumannii genome per cluster and work out what the extra T does to AdeN

v=SZ['Acinetobacter'][0][0].replace('.metadata.tsv',''); r=urllib.request.urlopen(f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Acinetobacter/latest_snps/Clusters/{v}.reference_target.cluster_list.tsv',timeout=200); next(r); PDa={}
for l in r: c=l.decode().rstrip('\n').split('\t'); PDa[c[3]]=c[0]
d=META['ab']; d['PDS']=d.asm_acc.map(PDa); e=d[d.scientific_name.fillna('').str.startswith('Acinetobacter baumannii')&~d.ast].sample(frac=1,random_state=5); print(len(e),e.PDS.notna().sum(),e.PDS.nunique())
one=e[e.PDS.notna()].drop_duplicates('PDS'); sing=e[e.PDS.isna()]; print(len(one),len(sing)); pick=pd.concat([one.sample(min(3200,len(one)),random_state=1),sing.sample(min(1300,len(sing)),random_state=1)]).asm_acc
CFG['aq']=CFG['ab']; REFS['aq']=REFS['ab']; ANN['aq']=ANN['ab']; META['aq']=META['ab']; META['kq']=META['kp']
for x in ('L.pkl','G.pkl','loci.pkl'): shutil.copy(f'{HH}/ab_{x}',f'{HH}/aq_{x}')
PICK['aq']=pick; print(mk('aq')); subprocess.Popen(run('aq',16),shell=True,start_new_session=True)
q,rr_=gene('ab','adeN'); print(rr_.to_dict()); p=tr(q); print(len(p),p); i=[(m.start(),m[0]) for m in re.finditer('T{6,}|A{6,}',q)]; print(i)
for s0,x in i:
    q2=q[:s0]+x[0]+q[s0:]; p2=tr(q2).split('*')[0]; print('gain',s0,len(p2),p2[-20:])

# ---- Speed up the pattern search and find the cluster list

f=N+'/src/healthscan.py'; s=open(f).read(); s=s.replace("return [(n,m[0].decode()) for n,x in GRAB for t in (q,r) for m in x.finditer(t)]","return [(n,t[max(0,m.start()-45):m.end()+75].decode()) for n,x in GRAB for t in (q,r) for m in x.finditer(t)]"); open(f,'w').write(s)
for a in ('kp','kq'): open(f'{HH}/{a}_grab.txt','w').write('ompK\tCC[ACGT]GA[AG]TT[CT]GG[ACGT]GG[ACGT]GA[CT]\n')
subprocess.run(['pkill','-f',f'healthscan.py {HH} kp ']); time.sleep(1)
print(subprocess.run('ps aux | grep -E "healthscan|pgrep" | grep -v grep | cut -c1-200',shell=True,capture_output=True,text=True).stdout)
b=get('https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Acinetobacter/latest_snps/Clusters/').decode(); print(re.findall(r'href="(PDG[^"]*)"',b))

# ---- Restart the queue and work out what the extra T does to AdeN

subprocess.run("pkill -f 'while pgrep -f'",shell=True); time.sleep(.5); subprocess.run(['pkill','-f','src/healthscan.py']); time.sleep(1)
v=re.findall(r'(PDG\d+\.\d+)\.reference_target\.cluster_list',b)[0]; r=urllib.request.urlopen(f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Acinetobacter/latest_snps/Clusters/{v}.reference_target.cluster_list.tsv',timeout=200); next(r); PDa={}
for l in r: c=l.decode().rstrip('\n').split('\t'); PDa[c[3]]=c[0]
d=META['ab']; d['PDS']=d.asm_acc.map(PDa); e=d[d.scientific_name.fillna('').str.startswith('Acinetobacter baumannii')&~d.ast].sample(frac=1,random_state=5); one=e[e.PDS.notna()].drop_duplicates('PDS'); sing=e[e.PDS.isna()]; print(len(e),len(one),len(sing)); pick=pd.concat([one.sample(min(3200,len(one)),random_state=1),sing.sample(min(1300,len(sing)),random_state=1)]).asm_acc
CFG['aq']=CFG['ab']; REFS['aq']=REFS['ab']; ANN['aq']=ANN['ab']; META['aq']=META['ab']; META['kq']=META['kp']
for x in ('L.pkl','G.pkl','loci.pkl'): shutil.copy(f'{HH}/ab_{x}',f'{HH}/aq_{x}')
PICK['aq']=pick; print(mk('aq'))
subprocess.Popen(run('kp',16)+'; '+run('kq',16),shell=True,start_new_session=True); subprocess.Popen(run('aq',16)+'; '+run('bp',16),shell=True,start_new_session=True)
q,rr_=gene('ab','adeN'); p=tr(q); print(len(p),p); i=[(m.start(),m[0]) for m in re.finditer('T{6,}|A{6,}',q)]; print(i)
for s0,x in i:
    q2=q[:s0]+x[0]+q[s0:]; p2=tr(q2).split('*')[0]; print('gain',s0,len(p2),p2[-25:])
time.sleep(15); print(subprocess.run(f'tail -qn1 {HH}/kp.log {HH}/aq.log',shell=True,capture_output=True,text=True).stdout)

# ---- S. aureus repeats against bloodstream infection within studies

RS['sa'],DT['sa']=sitescan('sa',['invasive'],['carriage']); R=samestudy('sa',['invasive'],['carriage']); RS['sa_s']=R
for lab in ('all','same study'):
    q=R[(R['mode']==lab)&(R.no>=15)]; print('sa',lab,len(q),'lambda',round(np.nanmedian(q.z**2)/.4549,2)); print(q.assign(product=q['product'].str[:40]).sort_values('p')['kind u usual gene product where no total y c z p'.split()].head(12).to_string())
R=samestudy('nm',['invasive'],['carriage']) if RS.update(dict(zip(['nm'],[None]))) else None

# ---- Susceptibility tests in S. aureus and A. baumannii against close relatives only

def astscan2(a,q90=.5,minr=40,mino=8):
    ids,O,SK,B=load(a); m=META[a].set_index('asm_acc').loc[ids]; k=m.ast.values; ids=[i for i,z in zip(ids,k) if z]; O=O[k]; SK=[s for s,z in zip(SK,k) if z]; m=m[k]; NB,ND,_=knn(SK); AS=pd.DataFrame([ast(s) for s in m.AST_phenotypes],index=m.index); T,u,sh,okr=tests_of(a,O,minch=10); q=rare(a,O)<=15; dm=np.median(ND[:,4]); near=ND<=max(dm*2,.02); out=[]
    for d in AS.columns:
        y=AS[d].map({'R':1.,'NS':1.,'I':.5,'SDD':.5,'DD':.5,'S':0.}).values; use=~np.isnan(y)&q
        if (y[use]==1).sum()<minr or (y[use]==0).sum()<minr: continue
        y=np.nan_to_num(y)
        for j,nm,ch,ok in T:
            if (ch&use).sum()<mino: continue
            I,g=comps(ch&use,NB); r=[]
            for i,o in zip(I,g):
                c=NB[i][near[i]]; c=c[(ok&~ch&use)[c]][:5]
                if len(c): r.append((o,y[i],y[c].mean()))
            if not r: continue
            f=pd.DataFrame(r,columns=list('oyc')).groupby('o').mean(); n=len(f)
            if n<mino: continue
            dd=f.y-f.c; se=dd.std(ddof=1)/n**.5; nz=dd[dd!=0]; out.append(dict(drug=d,j=j,kind=nm,no=n,total=len(set(g)),y=f.y.mean(),c=f.c.mean(),z=dd.mean()/se if se else 0,p=stats.wilcoxon(nz).pvalue if len(nz)>=5 else 1.))
    R=pd.DataFrame(out).join(ANN[a][['s','u','k','n','gene','tag','product','where']],on='j'); R['usual']=u[R.j]/ANN[a].k.values[R.j]; return R,AS,dm
for a in ('sa','ab'):
    R,AS_,dm=astscan2(a); RS[a+'_ast']=R; print('==',a,len(R),R.j.nunique(),'median 5th neighbour',round(dm,3),'lambda',round(np.nanmedian(R.z**2)/.4549,2)); print(R.assign(product=R['product'].str[:45]).sort_values('p')['drug kind u usual gene product where no total y c z p'.split()].head(16).round(4).to_string())
print(RS['ab_ast'].query("gene=='adeN'").to_string())
R=samestudy('sp',['invasive'],['carriage']); RS['sp_s']=R
for lab in ('same study',):
    q=R[(R['mode']==lab)&(R.no>=15)]; print('sp',lab,len(q),'lambda',round(np.nanmedian(q.z**2)/.4549,2)); print(q.assign(product=q['product'].str[:40]).sort_values('p')['kind u usual gene product where no total y c z p'.split()].head(8).to_string())
R=samestudy('nm',['invasive'],['carriage']) if 'nm' in DT else None

# ---- Read the porin loop sequences found in the Klebsiella genomes

def grabs(a):
    o={}
    with open(f'{HH}/{a}_scan.bin','rb') as h:
        while True:
            try: r=pickle.load(h)
            except Exception: break
            if len(r)>4: o[r[0]]=r[4]
    return o
gk=grabs('kp'); print(len(gk),collections.Counter(len(v) for v in gk.values()))
c=collections.Counter(s[45:45+18+21] for v in gk.values() for n,s in v); 
for s,k in c.most_common(25): print(k,s,tr(s))
Kx=K.set_index('asm_acc'); up=collections.Counter()
for i,v in gk.items():
    for n,s in v: up[(s[30:45],bool(Kx.GD.get(i)))]+=1
print(up.most_common(12))

# ---- Test the porin duplication against drug susceptibility

def l3(v):
    o=set()
    for n,s in v:
        if 'GACGTT' not in s[33:45]: continue      # ompK36: ...TGGACCGACGTTCTG before the loop
        t=s[45:]
        m=re.match(r'CCGGA[AG]TT[CT]GG[CT]GGCGA([CT].*?)A[CT]?CCTACGG?',t) or None
        x=t[18:]
        for nm,p in (('GD','GGCGACACCTA'),('TD','ACCGACACCTA'),('SD','AGCGACACCTA'),('D','GACACCTA'),('none','ACCTA')):
            if x.startswith(p): o.add(nm); break
        else: o.add('other:'+x[:15])
    return o.pop() if len(o)==1 else ('missing' if not o else 'mixed')
al=pd.Series({i:l3(v) for i,v in gk.items()}); print(al.value_counts().head(12).to_dict())
ids,O,SK,B=load('kp'); NBk,NDk,_=knn(SK); mk_=Kx.loc[ids].copy(); mk_['l3']=al.reindex(ids).values; print(pd.crosstab(mk_.l3,[mk_.GD,mk_.TD,mk_.D]).to_string())
ASk=pd.DataFrame([ast(s) for s in mk_.AST_phenotypes],index=ids); dup=mk_.l3.isin(['GD','TD','D']).values; wt=(mk_.l3=='none').values
I,g=comps(dup,NBk); print('dup',dup.sum(),'origins in AST set',len(set(g)))
def strat1(ch,wt,y,use,st):
    f=pd.DataFrame(dict(ch=ch,y=y,st=st))[use&(ch|wt)]; T=f.groupby('st').apply(lambda x:pd.Series(dict(a=(x.ch&(x.y==1)).sum(),b=(x.ch&(x.y==0)).sum(),c=(~x.ch&(x.y==1)).sum(),d=(~x.ch&(x.y==0)).sum()))); n=T.sum(1); T=T[n>0]; n=n[n>0]; R=T.a*T.d/n; S=T.b*T.c/n; o=R.sum()/S.sum() if S.sum() else np.inf; P=(T.a+T.d)/n; Q=(T.b+T.c)/n; v=(P*R).sum()/(2*R.sum()**2)+(P*S+Q*R).sum()/(2*R.sum()*S.sum())+(Q*S).sum()/(2*S.sum()**2) if S.sum() else np.nan; E=((T.a+T.b)*(T.a+T.c)/n).sum(); V=((T.a+T.b)*(T.c+T.d)*(T.a+T.c)*(T.b+T.d)/(n**2*np.maximum(n-1,1))).sum(); z=(T.a.sum()-E)/V**.5; return T,o,o*np.exp(-1.96*v**.5),o*np.exp(1.96*v**.5),2*stats.norm.sf(abs(z))
for d in ('meropenem','imipenem','ertapenem','cefepime','ceftazidime','ciprofloxacin','gentamicin','amikacin','trimethoprim-sulfamethoxazole'):
    y=ASk[d].map({'R':1.,'NS':1.,'I':0.,'S':0.,'SDD':0.,'DD':0.}).values; us=~np.isnan(y); y0=np.nan_to_num(y); T,o,lo,hi,p=strat1(dup,wt,y0,us,mk_.carb.values); T2,o2,lo2,hi2,p2=strat1(dup,wt,y0,us&(mk_.carb!='none').values,mk_.carb.values); z=matched(dup,wt,y0,us,NBk,st=pd.factorize(mk_.carb)[0]); print(f"{d:30s} OR {o:.2f} ({lo:.2f}-{hi:.2f}) p {p:.2g} | carbapenemase only {o2:.2f} ({lo2:.2f}-{hi2:.2f}) p {p2:.2g} | origins {z['no']}/{z.get('total')} {z.get('y',0):.2f} v {z.get('c',0):.2f} p {z['p']:.2g}")
    if d in ('meropenem','imipenem'): print(T.assign(dupR=(T.a/(T.a+T.b)).round(2),noR=(T.c/(T.c+T.d)).round(2)).to_string())
L=REFS['kp'][2]; A=ANN['kp']; j=A[(A.tag=='KPHS_18380')]; print(j.to_string()); 
for q in j.index: print(q,collections.Counter(O[:,q].tolist()).most_common(6), pd.crosstab(mk_.n29,O[:,q]).to_dict())

# ---- Rank all A. baumannii gene repeats by independent changes

def loadmany(tags):
    I=[];O=[];S=[];seen=set()
    for a in tags:
        i,o,s,_=load(a); k=[x not in seen for x in i]; seen|=set(i); I+=[x for x,z in zip(i,k) if z]; O.append(o[np.array(k)]); S+=[x for x,z in zip(s,k) if z]
    return I,np.concatenate(O),S
def recur2(a,ids,O,SK,extra=15,ks=None):
    NB,ND,nk=knn(SK); u,sh,okr=usual(O); W=O; A=ANN[a]; m=(okr>.8)&(sh<.01)&(A.k.values==1); rr=((W[:,m]<250)&(W[:,m]!=u[m][None])).sum(1); q=rr<=extra; rows=[]
    for j in np.where((okr>.6)&(A['where'].values=='in')&(A.k.values%3!=0))[0]:
        w=O[:,j].astype(int); ok=(w<250)&q; us=(w[ok]==u[j]).mean()
        if us<.8: continue
        sm=ok&(w<u[j])&((u[j]-w)%3!=0); lg=ok&(w>u[j])&((w-u[j])%3!=0); rows.append((j,len(set(comps(sm,NB)[1])) if sm.any() else 0,len(set(comps(lg,NB)[1])) if lg.any() else 0,sm.sum(),lg.sum(),ok.sum()))
    R=pd.DataFrame(rows,columns='j loss gain nloss ngain n'.split()).join(A[['s','e','u','k','gene','tag','product']],on='j'); R['usual']=u[R.j]/A.k.values[R.j]; g=REFS[a][1].set_index('tag'); R['pos']=[(s-g.s[t])/(g.e[t]-g.s[t]) if g.st[t]=='+' else (g.e[t]-e)/(g.e[t]-g.s[t]) for s,e,t in zip(R.s,R.e,R.tag)]; R['tot']=R.loss+R.gain; return R,NB,ND,rr,u
IA,OA,SA=loadmany(['ab','aq']); t=time.time(); RA,NBA,NDA,rrA,uA=recur2('ab',IA,OA,SA); print(len(IA),'excluded',(rrA>15).sum(),'repeats',len(RA),round(time.time()-t)); 
x=RA[(RA.k==1)&RA.u.isin(['A','T'])&(RA.usual==6)]; print('six-base A/T repeats in genes',len(x),'median tot',x.tot.median(),x.tot.describe().round(2).to_dict())
in_=RA[(RA.pos>.02)&(RA.pos<.9)]; print('all in 2-90% of gene',len(in_),in_.tot.median()); print(in_.assign(product=in_['product'].str[:50]).sort_values('tot',ascending=False)['u usual gene product pos loss gain nloss ngain n'.split()].head(22).round(2).to_string())
r=RA[RA.gene=='adeN']; print(r[['u','usual','pos','loss','gain','nloss','ngain','n']].to_string())

# ---- Exact tests for adeN and the duplication by enzyme and year

def pairs(ch,ref,y,use,NB,st=None,m=5):
    I,g=comps(ch,NB); r=[]
    for i,o in zip(I,g):
        if not use[i]: continue
        c=NB[i]; q=ref[c]&use[c]
        if st is not None: q&=(st[c]==st[i])
        c=c[q][:m]
        if len(c): r.append((o,y[i],y[c].mean(),1))
    f=pd.DataFrame(r,columns=['o','y','c','n']); return f.groupby('o').agg(y=('y','mean'),c=('c','mean'),n=('n','sum'))
def signflip(d,B=200000,seed=1):
    d=np.asarray(d); n=len(d)
    if n<=18: s=np.array(np.meshgrid(*[[-1,1]]*n)).reshape(n,-1).T; x=(s*d).mean(1); return (np.abs(x)>=abs(d.mean())-1e-12).mean()
    s=np.random.default_rng(seed).choice([-1,1],(B,n)); return ((np.abs((s*d).mean(1))>=abs(d.mean())-1e-12).sum()+1)/(B+1)
ab=DT['ab_r']; ids=ab['ids']; j=RC['ab'].query("gene=='adeN'").j.iloc[0]; w=ab['O'][:,j].astype(int); ch=w==7; ref=w==6; m=ab['m']; ASb=pd.DataFrame([ast(s) for s in m.AST_phenotypes],index=m.index)
cls={'trimethoprim-sulfamethoxazole':'exported','ciprofloxacin':'exported','levofloxacin':'exported','ampicillin-sulbactam':'','cefepime':'','ceftazidime':'','tetracycline':'','meropenem':'','imipenem':'','gentamicin':'amino','tobramycin':'amino','amikacin':'amino'}
ADT=[]
for d in cls:
    y=ASb[d].map({'R':1.,'NS':1.,'I':0.,'S':0.,'SDD':0,'DD':0}).values.astype(float); us=~np.isnan(y); f=pairs(ch,ref,np.nan_to_num(y),us,ab['NB']); dd=f.y-f.c; ADT.append((d,len(f),f.y.mean(),f.c.mean(),signflip(dd),int((ch&us).sum()),np.nanmean(y[ch&us]),int((ref&us).sum()),np.nanmean(y[ref&us])))
ADT=pd.DataFrame(ADT,columns='drug origins own rel p n share nref shareref'.split()); print(ADT.round(3).to_string())
# any two of the listed substrates combined
y=np.nanmean(np.column_stack([ASb[d].map({'R':1.,'NS':1.,'I':0.,'S':0.}).values.astype(float) for d in ('trimethoprim-sulfamethoxazole','ciprofloxacin')]),axis=1); us=~np.isnan(y); f=pairs(ch,ref,np.nan_to_num(y),us,ab['NB']); print(f.round(2).to_string(),signflip(f.y-f.c))
K['year']=pd.to_numeric(K.collection_date.fillna('').str.extract(r'((?:19|20)\d\d)')[0]); K['dup']=K.GD|K.TD|K.D; t=K[(K.carb!='none')&K.year.between(2005,2026)]; print(t.groupby([(t.year//2*2).astype(int),'carb']).dup.agg(['mean','size']).unstack().round(2).to_string()); print(K.groupby('carb').dup.agg(['mean','sum','size']).round(3).to_string())
print('distinct clusters with dup',K[K.dup].PDS.nunique(),'mixed',(K[K.PDS.notna()].groupby('PDS').dup.mean().between(1e-9,1-1e-9)).sum()); cy=K[K.dup].geo_loc_name.fillna('').str.split(':').str[0]; print(cy.nunique(),cy.value_counts().head(10).to_dict())

# ---- Repeats against invasive disease within studies, four species

SITE={}
for a,ca,co in (('nm',['invasive'],['carriage']),('sp',['invasive'],['carriage']),('sa',['invasive'],['carriage']),('hi',['invasive'],['carriage','ear','lower airway'])):
    t=time.time()
    if a not in DT or len(DT[a]['ids'])<{'nm':9000,'sp':2900,'sa':9800,'hi':6000}[a]: 
        ids,O,SK,B=load(a); NB,ND,_=knn(SK); DT[a]=dict(ids=ids,O=O,NB=NB,ND=ND,m=META[a].set_index('asm_acc').loc[ids]); del SK
    R=samestudy(a,ca,co); q=R[(R['mode']=='same study')&(R.no>=20)].copy(); lam=np.nanmedian(q.z**2)/.4549; q['padj']=2*stats.norm.sf(q.z.abs()/max(lam,1)**.5); q['q']=stats.false_discovery_control(q.padj.fillna(1)); m=DT[a]['m']; ns=(int(m.site.isin(ca).sum()),int(m.site.isin(co).sum())); SITE[a]=(q,lam,ns,len(DT[a]['ids'])); d=DT[a]
    print('==',a,'genomes',len(d['ids']),ns,'tests',len(q),'repeats',q.j.nunique(),'lambda',round(lam,2),'min q',q.q.min().round(3),round(time.time()-t)); print(q.assign(product=q['product'].str[:40]).sort_values('p')['kind u usual gene product where no y c z p padj q'.split()].head(7).round(4).to_string())
    if a in ('nm','sp','hi'): DT[a]={k:d[k] for k in ('ids','m')}; 
pickle.dump(SITE,open(HH+'/site.pkl','wb')); print(subprocess.run(f'tail -qn1 {HH}/kq.log {HH}/bp.log; free -m | sed -n 2p',shell=True,capture_output=True,text=True).stdout)

# ---- First look at whooping cough repeats, vaccine antigens first

ANN['bp']=annot('bp'); ids,O,SK,B=load('bp'); mb=BPA.set_index('asm_acc').loc[ids]; print(len(ids),mb.level.value_counts().to_dict())
RB,NBb,NDb,rrb,ub=recur2('bp',ids,O,SK); print('repeats in genes',len(RB),RB.tot.median(),(RB.tot>0).sum()); print(RB.assign(product=RB['product'].str[:55]).sort_values('tot',ascending=False)['u k usual gene product pos loss gain nloss ngain n'.split()].head(25).round(2).to_string())
A=ANN['bp'].assign(usual=ub/ANN['bp'].k); vx=A[A.gene.isin(['prn','fhaB','fim2','fim3','ptxA','ptxB','ptxC','ptxD','ptxE','fimB','fimC','fimD','bvgS','bvgA','fhaC'])|A['product'].fillna('').str.contains('pertactin|fimbrial|hemagglutinin',case=False)]
yr=mb.year.values; per=np.select([yr<1997,(yr>=1997)&(yr<2010),(yr>=2010)&(yr<2018),yr>=2018],[0,1,2,3],-1)
for j in vx.index:
    w=O[:,j].astype(int); ok=w<250; v=w[ok]; 
    if ok.sum()<200 or (v!=ub[j]).sum()<4: continue
    print(A.gene[j],A['product'][j][:40] if isinstance(A['product'][j],str) else '',A['where'][j],A.u[j],A.usual[j],{int(k)//A.k[j]:c for k,c in collections.Counter(v.tolist()).most_common(6)},'by period (share changed, n):',[(round((w[ok&(per==p)]!=ub[j]).mean(),3),int((ok&(per==p)).sum())) for p in range(4)])

# ---- Compare long-read and short-read genomes at the fhaB repeat

top=RB.sort_values('tot',ascending=False).head(12); lev=np.where(mb.level.isin(['Complete Genome','Chromosome']),'complete','draft')
for r in top.itertuples():
    w=O[:,r.j].astype(int); ok=w<250; print(f"{str(r.gene):14s} {r.u[:5]}{r.usual:.0f}", {l:(round((w[ok&(lev==l)]<ub[r.j]).mean(),3),round((w[ok&(lev==l)]>ub[r.j]).mean(),3),int((ok&(lev==l)).sum())) for l in ('complete','draft')})
j=RB[RB.gene=='fhaB'].sort_values('tot').j.iloc[-1]; w=O[:,j].astype(int); ok=w<250; bpj=mb.bioproject.values; t=pd.DataFrame(dict(p=bpj[ok],l=lev[ok],g9=w[ok]<10,y=yr[ok])).groupby(['p','l']).agg(n=('g9','size'),share=('g9','mean'),y0=('y','min'),y1=('y','max')).sort_values('n',ascending=False).head(14); print(t.to_string())
print(mb.country.fillna('').str.split(':').str[0][ok&(lev=='complete')].value_counts().head(6).to_dict())

# ---- Identify the receptor and finalise the A. baumannii ranking

subprocess.run(['pkill','-f',f'healthscan.py {HH} bp ']); sys.path.insert(0,'/tmp/bp')
from Bio import Align
from Bio.Align import substitution_matrices
al_=Align.PairwiseAligner(); al_.substitution_matrix=substitution_matrices.load('BLOSUM62'); al_.open_gap_score=-11; al_.extend_gap_score=-1; al_.mode='global'; al_.end_gap_score=0 if hasattr(al_,'end_gap_score') else 0
def ident(a,b):
    x=al_.align(a,b)[0]; A1,B1=x[0],x[1]; m=sum(p==q for p,q in zip(A1,B1) if p!='-' and q!='-'); n=sum(p!='-' and q!='-' for p,q in zip(A1,B1)); return round(100*m/n,1),n
import gzip
sP=''.join(gzip.open(CL+'/pa_ref.fna.gz','rt').read().split('>')[1].split('\n')[1:]).upper(); GP=pd.read_pickle(CL+'/pa_G.pkl')
def pg(t):
    r=GP[(GP.tag==t)].iloc[0]; q=sP[r.s-1:r.e]; return tr(q if r.st=='+' else rc(q)).rstrip('*')
q,_=gene('ab','ACICU_RS08565'); pX=tr(q).rstrip('*'); print(len(pX),pX[:60])
T_=GP[GP['prod'].fillna('').str.contains('TonB|siderophore|receptor',case=False)]; sc=[]
for t in T_.tag:
    p=pg(t)
    if len(p)>500: sc.append((ident(pX,p),t,GP.set_index('tag').gene[t],GP.set_index('tag')['prod'][t]))
print(sorted(sc,reverse=True)[:5])
# all A. baumannii receptors against PirA and PiuA of P. aeruginosa
GA=REFS['ab'][1]; rec=GA[GA['prod'].fillna('').str.contains('TonB-dependent|siderophore receptor',case=False)]
for nm,t in (('PirA','PA0931'),('PiuA','PA4514'),('PiuD?','PA1922')):
    b_=sorted([(ident(tr(gene('ab',x)[0]).rstrip('*'),pg(t)),x) for x in rec.tag],reverse=True)[:3]; print(nm,b_)
IA,OA,SA=loadmany(['ab','aq']); RA,NBA,NDA,rrA,uA=recur2('ab',IA,OA,SA); print(len(IA),len(RA),(rrA>15).sum()); r=RA[RA.gene=='adeN'].sort_values('tot').iloc[-1]; print(r.to_dict()); print('rank',(RA.tot>=r.tot).sum(),'gain rank',(RA.gain>=r.gain).sum())
w=OA[:,int(r.j)].astype(int); ch=(w==7)&(rrA<=15); I,g=comps(ch,NBA); cn=pd.Series(g).value_counts(); print('origins',len(cn),'with 2+ genomes',(cn>1).sum(),cn.head(8).to_dict()); mA=META['ab'].drop_duplicates('asm_acc').set_index('asm_acc').loc[IA]; print(mA[ch].site.fillna('unknown').value_counts().to_dict(), mA[ch].bioproject_acc.nunique(), mA[ch].geo_loc_name.fillna('').str.split(':').str[0].value_counts().head(10).to_dict())

# ---- Identify the receptor and finalise the A. baumannii ranking

al_=Align.PairwiseAligner(); al_.substitution_matrix=substitution_matrices.load('BLOSUM62'); al_.mode='local'; al_.open_gap_score=-11; al_.extend_gap_score=-1
print(sorted([(ident(pX,pg(t)),t,GP.set_index('tag').gene[t],GP.set_index('tag')['prod'][t]) for t in T_.tag if len(pg(t))>500],reverse=True)[:4]) if 'T_' in globals() else None
q,_=gene('ab','ACICU_RS08565'); pX=tr(q).rstrip('*'); T_=GP[GP['prod'].fillna('').str.contains('TonB|siderophore|receptor',case=False)]; print(len(pX)); print(sorted([(ident(pX,pg(t)),t,GP.set_index('tag').gene[t],GP.set_index('tag')['prod'][t]) for t in T_.tag if len(pg(t))>500],reverse=True)[:4])
GA=REFS['ab'][1]; rec=GA[GA['prod'].fillna('').str.contains('TonB-dependent|siderophore receptor',case=False)]
for nm,t in (('PirA','PA0931'),('PiuA','PA4514'),('PA1922','PA1922')):
    b_=sorted([(ident(tr(gene('ab',x)[0]).rstrip('*'),pg(t)),x) for x in rec.tag],reverse=True)[:3]; print(nm,b_)
IA,OA,SA=loadmany(['ab','aq']); RA,NBA,NDA,rrA,uA=recur2('ab',IA,OA,SA); print(len(IA),len(RA),(rrA>15).sum()); r=RA[RA.gene=='adeN'].sort_values('tot').iloc[-1]; print(r.to_dict()); print('rank',(RA.tot>=r.tot).sum(),'gain rank',(RA.gain>=r.gain).sum()); print(RA[RA.tag=='ACICU_RS08565'][['u','usual','pos','loss','gain','nloss','n']].to_string())
w=OA[:,int(r.j)].astype(int); ch=(w==7)&(rrA<=15); I,g=comps(ch,NBA); cn=pd.Series(g).value_counts(); print('origins',len(cn),'with 2+ genomes',(cn>1).sum(),cn.head(8).to_dict()); mA=META['ab'].drop_duplicates('asm_acc').set_index('asm_acc').loc[IA]; print(mA[ch].site.fillna('unknown').value_counts().to_dict(), mA[ch].bioproject_acc.nunique(), mA[ch].geo_loc_name.fillna('').str.split(':').str[0].value_counts().head(10).to_dict())
pickle.dump(dict(ids=IA,R=RA,NB=NBA,ND=NDA,rare=rrA,usual=uA,O=np.where(OA<250,OA,255)[:, [int(r.j)]]),open(HH+'/ab_final.pkl','wb'))

# ---- Identify the receptor and finalise the A. baumannii ranking

def ident(a,b):
    x=al_.align(a,b)[0]; A1,B1=x[0],x[1]; m=sum(p==q for p,q in zip(A1,B1) if p!='-' and q!='-'); n=sum(p!='-' and q!='-' for p,q in zip(A1,B1)); return round(100*m/n,1),n
sP=''.join(gzip.open(CL+'/pa_ref.fna.gz','rt').read().split('>')[1].split('\n')[1:]).upper(); GP=pd.read_pickle(CL+'/pa_G.pkl')
def pg(t):
    r=GP[(GP.tag==t)].iloc[0]; q=sP[r.s-1:r.e]; return tr(q if r.st=='+' else rc(q)).rstrip('*')
q,_=gene('ab','ACICU_RS08565'); pX=tr(q).rstrip('*'); T_=GP[GP['prod'].fillna('').str.contains('TonB|siderophore|receptor',case=False)]; tg=[t for t in T_.tag if len(pg(t))>500]; print(len(pX),len(tg)); gn=GP.drop_duplicates('tag').set_index('tag'); print(sorted([(ident(pX,pg(t)),t,gn.gene[t],gn['prod'][t]) for t in tg],reverse=True)[:4])
GA=REFS['ab'][1]; rec=GA[GA['prod'].fillna('').str.contains('TonB-dependent|siderophore receptor',case=False)]
for nm,t in (('PirA','PA0931'),('PiuA','PA4514'),('PA1922','PA1922')):
    b_=sorted([(ident(tr(gene('ab',x)[0]).rstrip('*'),pg(t)),x) for x in rec.tag],reverse=True)[:3]; print(nm,b_)
IA,OA,SA=loadmany(['ab','aq']); RA,NBA,NDA,rrA,uA=recur2('ab',IA,OA,SA); print(len(IA),len(RA),(rrA>15).sum()); r=RA[RA.gene=='adeN'].sort_values('tot').iloc[-1]; print(r.to_dict()); print('rank',(RA.tot>=r.tot).sum(),'gain rank',(RA.gain>=r.gain).sum()); print(RA[RA.tag=='ACICU_RS08565'][['u','usual','pos','loss','gain','nloss','n']].to_string())
w=OA[:,int(r.j)].astype(int); ch=(w==7)&(rrA<=15); I,g=comps(ch,NBA); cn=pd.Series(g).value_counts(); print('origins',len(cn),'with 2+ genomes',(cn>1).sum(),cn.head(8).to_dict()); mA=META['ab'].drop_duplicates('asm_acc').set_index('asm_acc').loc[IA]; print(mA[ch].site.fillna('unknown').value_counts().to_dict(), mA[ch].bioproject_acc.nunique(), mA[ch].geo_loc_name.fillna('').str.split(':').str[0].value_counts().head(10).to_dict())
pickle.dump(dict(ids=IA,R=RA,NB=NBA,ND=NDA,rare=rrA,usual=uA,O=OA[:, [int(r.j)]]),open(HH+'/ab_final.pkl','wb'))

# ---- Check the adeN gains in raw sequencing reads

F_=pickle.load(open(HH+'/ab_final.pkl','rb')); IA=F_['ids']; w=F_['O'][:,0].astype(int); good=F_['rare']<=15; print(collections.Counter(w[good].tolist())); long_=good&(w>6)&(w<250); I,g=comps(long_,F_['NB']); print('gain origins',len(set(g)),collections.Counter(w[long_].tolist()))
S,G,L=REFS['ab']; lo=L.loc[15320]; lf=S[lo.s-14:lo.s]; rf=S[lo.e:lo.e+14]; print(lf,lo.u,rf); pat=re.compile((lf+'(T{3,12})'+rf).encode()); pr=re.compile((rc(rf)+'(A{3,12})'+rc(lf)).encode())
mA=META['ab'].drop_duplicates('asm_acc').set_index('asm_acc').loc[IA]; first={}; 
for i,o in zip(I,g): first.setdefault(o,[]).append(i)
def runs_of(bs):
    b=get(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bs}&result=read_run&fields=run_accession,instrument_platform,fastq_ftp,fastq_bytes&format=tsv').decode().strip().split('\n')[1:]
    return [x.split('\t') for x in b if 'ILLUMINA' in x and 'ftp.' in x]
def readcount(i,maxmb=70):
    bs=mA.biosample_acc.iloc[i]
    for r in runs_of(bs)[:2]:
        u='https://'+r[2].split(';')[0]
        try:
            h=urllib.request.urlopen(u,timeout=60); z=zlib.decompressobj(31); c=collections.Counter(); got=0; tail=b''
            while got<maxmb<<20:
                d=h.read(1<<20)
                if not d: break
                got+=len(d); o=z.decompress(d)
                while z.eof and z.unused_data: uu=z.unused_data; z=zlib.decompressobj(31); o+=z.decompress(uu)
                t=tail+o; k=t.rfind(b'\n')+1; tail=t[k:]; t=t[:k]
                for m in pat.finditer(t): c[len(m[1])]+=1
                for m in pr.finditer(t): c[len(m[1])]+=1
                if sum(c.values())>=40: break
            return IA[i],int(w[i]),dict(c),r[0]
        except Exception as e: err=repr(e)[:80]; continue
    return IA[i],int(w[i]),None,None
def tryo(o):
    for i in first[o][:4]:
        x=readcount(i)
        if x[2]: return (o,)+x
    return (o,IA[first[o][0]],int(w[first[o][0]]),None,None)
rng=np.random.default_rng(2); ctl=rng.choice(np.where(good&(w==6))[0],14,replace=False)
with ThreadPoolExecutor(8) as ex: AR=list(ex.map(tryo,list(first))); CR=list(ex.map(readcount,ctl))
for x in AR: print(x)
print('controls'); [print(x) for x in CR]
pickle.dump((AR,CR),open(HH+'/adeN_reads.pkl','wb'))

# ---- Count independent porin duplications and rank all Klebsiella gene repeats

gq=grabs('kq'); gk=grabs('kp'); IK,OK_,SKk=loadmany(['kp','kq']); alq=pd.Series({i:l3(v) for i,v in {**gk,**gq}.items()}); mk2=Kx.loc[[i for i in IK]].copy(); mk2['l3']=alq.reindex(IK).values; print(len(IK),mk2.l3.value_counts().head(8).to_dict()); print('agree',((mk2.l3=='GD')==mk2.GD).mean(),((mk2.l3=='TD')==mk2.TD).mean(),((mk2.l3=='D')==mk2.D).mean())
t=time.time(); RK,NBK,NDK,rrK,uK=recur2('kp',IK,OK_,SKk); print(len(RK),RK.tot.median(),round(time.time()-t))
def orig_n(ch): return len(set(comps(ch,NBK)[1]))
for a in ('GD','TD','D'): print(a,'origins',orig_n((mk2.l3==a).values),'genomes',(mk2.l3==a).sum())
dupK=mk2.l3.isin(['GD','TD','D']).values; I,g=comps(dupK,NBK); print('any duplication: groups',len(set(g)))
r5=RK[(RK.tag=='KPHS_18380')]; print(r5[['u','usual','pos','loss','gain','nloss','ngain','n']].to_string())
in_=RK[(RK.pos>.02)&(RK.pos<.9)]; print(len(in_),in_.tot.median()); print(in_.assign(product=in_['product'].str[:50]).sort_values('tot',ascending=False)['u usual gene product pos loss gain nloss ngain n'.split()].head(30).round(2).to_string())
pickle.dump(dict(ids=IK,l3=mk2.l3.values,R=RK,NB=NBK,rare=rrK),open(HH+'/kp_final.pkl','wb'))

# ---- Examine the acrR repeat and other pump regulators

x=RK[(RK.k==1)&RK.u.isin(['G','C'])&(RK.usual==6)]; r=RK[RK.gene.str.contains('KPHS_11900')|(RK['product'].fillna('').str.contains('AcrR'))]; print(r[['j','u','usual','pos','loss','gain','nloss','ngain','n','tag']].to_string()); a_=r.sort_values('tot').iloc[-1]; print('six-base G/C in genes',len(x),'median',x.tot.median(),'rank',(x.tot>=a_.tot).sum(),x.sort_values('tot',ascending=False)[['gene','product','pos','loss','gain','n']].head(5).to_string()); print('rank all',(RK.tot>=a_.tot).sum(),'of',len(RK))
q,g_=gene('kp',a_.tag); p=tr(q); print(g_.st,len(p)-1,p); print([(m.start(),m[0]) for m in re.finditer('G{5,}|C{5,}|A{5,}|T{5,}',q)])
mm=[m for m in re.finditer('G{6}|C{6}',q)][0]; s0=mm.start(); b_=mm[0][0]
for nm,q2 in (('loss',q[:s0]+q[s0+1:]),('gain',q[:s0]+b_+q[s0:])): p2=tr(q2).split('*')[0]; print(nm,len(p2),'first altered',next(i for i,(c,d) in enumerate(zip(p,p2)) if c!=d)+1)
reg=['acrR','ramR','oqxR','marR','soxR','mgrB','envR','acrS','lrhA','nfsA','nfsB','cirA','fepA']; print(RK[RK.gene.isin(reg)|RK['product'].fillna('').str.contains('RamR|OqxR|MarR family|repressor AcrR|ferric|enterobactin|catecholate|MgrB|OmpK',case=False)].query('tot>=3')[['gene','product','u','usual','pos','loss','gain','n']].sort_values('loss',ascending=False).head(14).to_string())
# A. baumannii regulators and P. aeruginosa pump repressors
print(RA[RA['product'].fillna('').str.contains('Ade[A-Z]|efflux|TetR/AcrR|MarR',case=False)].query('tot>=4')[['gene','tag','product','u','usual','pos','loss','gain','n']].sort_values('loss',ascending=False).head(12).to_string())
# susceptibility: acrR
ids,Oo,SKo,_=load('kp'); NBo,_,_=knn(SKo); w=Oo[:,int(a_.j)].astype(int); ch=(w<250)&((w-6)%3!=0); ref=w==6; print(collections.Counter(w.tolist())); print('origins in AST set',len(set(comps(ch,NBo)[1])))
for d in ('ciprofloxacin','levofloxacin','tigecycline','tetracycline','cefoxitin','cefepime','ceftriaxone','meropenem','ertapenem','chloramphenicol','trimethoprim-sulfamethoxazole','gentamicin','amikacin'):
    y=ASk[d].map({'R':1.,'NS':1.,'I':0.5,'S':0.,'SDD':0.5,'DD':0.5}).reindex(ids).values; us=~np.isnan(y); f=pairs(ch,ref,np.nan_to_num(y),us,NBo); print(f"{d:30s} origins {len(f)} {f.y.mean():.2f} v {f.c.mean():.2f} p {signflip(f.y-f.c) if len(f)>1 else np.nan:.2g} | crude {np.nanmean(y[ch&us]):.2f} ({(ch&us).sum()}) v {np.nanmean(y[ref&us]):.2f} ({(ref&us).sum()})")

# ---- Look at pump repressors in Pseudomonas and gonorrhoea

z=np.load('/work/STR_prokaryotes_data/7_Intermediate_files/clinical/repeat_lengths_P_aeruginosa.npz',allow_pickle=True); OP,NP_=z['lengths'],z['neighbors']; Lp=pd.read_pickle(CL+'/pa_L.pkl').reset_index(drop=True); print(OP.shape,len(Lp))
SG,GG=None,pd.read_pickle(CL+'/ng_G.pkl')
def rank_known(O,NB,L,G,names,extra=None):
    u,sh,ok=usual(O); st=G.s.values; rows=[]
    want=G[G.gene.isin(names)|G.tag.isin(names)]
    # every homopolymer in genes: independent frame changes
    for j in np.where((L.k.values==1)&(ok>.6))[0]:
        s=L.s[j]+1; q=np.searchsorted(st,s,'right')-1; h=-1
        for x in (q,q-1):
            if x>=0 and G.e.values[x]>=s: h=x; break
        if h<0: continue
        w=O[:,j].astype(int); k=w<250; 
        if (w[k]==u[j]).mean()<.8: continue
        lo=k&(w<u[j])&((u[j]-w)%3!=0); ga=k&(w>u[j])&((w-u[j])%3!=0); rows.append((G.gene.values[h],G.tag.values[h],L.u[j],u[j],len(set(comps(lo,NB)[1])) if lo.any() else 0,len(set(comps(ga,NB)[1])) if ga.any() else 0,int(k.sum()),(L.s[j]-G.s.values[h])/(G.e.values[h]-G.s.values[h])))
    R=pd.DataFrame(rows,columns='gene tag u usual loss gain n rel'.split()); R['tot']=R.loss+R.gain; R['gc']=R.u.isin(['G','C']); R['pct']=R.groupby(['gc','usual']).tot.rank(pct=True,method='min'); return R
t=time.time(); RP=rank_known(OP,NP_,Lp,GP,None or []); print(len(RP),round(time.time()-t)); kn=['mexR','nfxB','mexZ','nalC','nalD','amrR','mexL','mexT','mexS','PA3678','PA3721','PA2020','PA3574']; print(RP[RP.gene.isin(kn)|RP.tag.isin(kn)].sort_values('tot',ascending=False).to_string()); print(RP.groupby(['gc','usual']).tot.agg(['size','median','max']).to_string())
D_=pickle.load(open(CL+'/ng_scan.pkl','rb')); kn_=pickle.load(open(CL+'/ng_knn.pkl','rb')); ON=np.array([D_[i][0] for i in kn_[0]]); LN=pd.read_pickle(CL+'/ng_L.pkl').reset_index(drop=True); RN=rank_known(ON,kn_[1],LN,GG,[]); print(RN[RN.gene.isin(['mtrR','mtrA','farR'])|RN.tag.isin(GG[GG['prod'].fillna('').str.contains('MtrR|FarR|MtrA',regex=True)].tag)].to_string()); del D_

# ---- Rule out sequencing artefacts at acrR and adeN by assembly type

def asminfo(sp,want):
    r=urllib.request.urlopen(f'https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/{sp}/assembly_summary.txt',timeout=300); o={}; h=None; want=set(want)
    for l in r:
        c=l.decode('utf-8','replace').rstrip('\n').split('\t')
        if c[0].startswith('#'): h=[x.lstrip('# ') for x in c]; continue
        if c[0] in want: d=dict(zip(h,c)); o[c[0]]=(d['assembly_level'],int(d.get('contig_count') or 0) if (d.get('contig_count') or '0').isdigit() else 0)
    return o
LVk=asminfo('Klebsiella_pneumoniae',IK); LVa=asminfo('Acinetobacter_baumannii',IA); lk=np.array([LVk.get(i,('?',0))[0] for i in IK]); la=np.array([LVa.get(i,('?',0))[0] for i in IA]); print(collections.Counter(lk),collections.Counter(la))
wk=OK_[:,int(a_.j)].astype(int); okk=(wk<250)&(rrK<=15); print('acrR',collections.Counter(wk[okk].tolist())); chk=okk&((wk-6)%3!=0)
wa=F_['O'][:,0].astype(int); oka=(wa<250)&(F_['rare']<=15); cha=oka&((wa-6)%3!=0)
for nm,l,ch,ok,NB in (('acrR',lk,chk,okk,NBK),('adeN',la,cha,oka,NBA)):
    fin=np.isin(l,['Complete Genome','Chromosome']); print(nm,'finished',ch[fin].sum(),ok[fin].sum(),round(ch[fin].sum()/ok[fin].sum(),4),'draft',ch[~fin].sum(),ok[~fin].sum(),round(ch[~fin].sum()/ok[~fin].sum(),4)); I,g=comps(ch,NB); f=pd.DataFrame(dict(i=I,g=g,fin=fin[I])); gg=f.groupby('g').agg(n=('i','size'),dr=('fin',lambda x:(~x).any())); print(' origins',len(gg),'with a draft genome',gg.dr.sum(),'with 2+',(gg.n>1).sum())
# table percentile
for nm,R,g_,cls in (('acrR',RK,'KPHS_11900',['G','C']),('adeN',RA,'ACICU_RS10555',['A','T'])):
    x=R[(R.k==1)&R.u.isin(cls)&(R.usual==6)]; r=x[x.tag==g_].sort_values('tot').iloc[-1]; m=x[(x.pos>.02)&(x.pos<.9)]; print(nm,'all',len(x),(x.tot>=r.tot).sum(),'median',x.tot.median(),'mid gene',len(m),(m.tot>=r.tot).sum(),m.tot.median(), m.sort_values('tot',ascending=False)[['gene','product','tot']].head(4).values.tolist())
bs=mA.biosample_acc.iloc[first[0][0]]; u=f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bs}&result=read_run&fields=run_accession,instrument_platform,fastq_ftp,fastq_bytes&format=tsv'
try: print(bs,urllib.request.urlopen(u,timeout=60).read()[:400])
except Exception as e: print(repr(e), e.read()[:200] if hasattr(e,'read') else '')

# ---- Check acrR and adeN changes in raw reads, one isolate per lineage

def pats(sp,j):
    S,G,L=REFS[sp]; l=L.loc[j]; a,b=S[l.s-13:l.s],S[l.e:l.e+13]; c=l.u; r=rc(c); return re.compile(f'{a}({c}{{3,14}}){b}'.encode()),re.compile(f'{rc(b)}({r}{{3,14}}){rc(a)}'.encode())
ERR=collections.Counter()
def reads(acc,bs,pt,maxmb=60,need=25):
    rr=[]
    for k in range(4):
        try: rr=[x.split('\t') for x in urllib.request.urlopen(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bs}&result=read_run&fields=run_accession,instrument_platform,fastq_ftp&format=tsv',timeout=40).read().decode().strip().split('\n')[1:]]; break
        except Exception as e: ERR['portal '+repr(e)[:40]]+=1; time.sleep(2+3*k)
    rr=[r for r in rr if r[1]=='ILLUMINA' and 'ftp.' in r[2]]
    if not rr: ERR['no run']+=1; return acc,None,None
    c=collections.Counter()
    for u in rr[0][2].split(';')[-2:]:
        got=0; tail=b''; z=zlib.decompressobj(31); h=None; tr_=0
        while got<maxmb<<20:
            try:
                if h is None: h=urllib.request.urlopen(urllib.request.Request('https://'+u,headers={'Range':f'bytes={got}-'}),timeout=40)
                d=h.read(1<<20)
            except Exception as e:
                ERR['read '+repr(e)[:40]]+=1; h=None; tr_+=1; time.sleep(2*tr_)
                if tr_>4: break
                continue
            if not d: break
            got+=len(d); o=z.decompress(d)
            while z.eof and z.unused_data: x=z.unused_data; z=zlib.decompressobj(31); o+=z.decompress(x)
            t=tail+o; k=t.rfind(b'\n')+1; tail=t[k:]; t=t[:k]
            for p in pt:
                for m in p.finditer(t): c[len(m[1])]+=1
            if sum(c.values())>=need: return acc,dict(c),rr[0][0]
    return acc,dict(c),rr[0][0]
def job(nm,ch,NB,IDS,met,sp,j,w,ncand=3):
    I,g=comps(ch,NB); by=collections.defaultdict(list); [by[o].append(i) for i,o in zip(I,g)]; pt=pats(sp,j)
    def f(o):
        for i in by[o][:ncand]:
            x=reads(IDS[i],met.biosample_acc.get(IDS[i]),pt)
            if x[1]: return (o,int(w[i]))+x
        return (o,int(w[by[o][0]]),IDS[by[o][0]],None,None)
    with ThreadPoolExecutor(5) as ex: return list(ex.map(f,by))
mKm=META['kp'].drop_duplicates('asm_acc').set_index('asm_acc'); mAm=META['ab'].drop_duplicates('asm_acc').set_index('asm_acc'); t=time.time()
RD={}; RD['acrR']=job('acrR',chk,NBK,IK,mKm,'kp',int(a_.j),wk); print(round(time.time()-t),ERR); RD['adeN']=job('adeN',cha,NBA,IA,mAm,'ab',15320,wa); print(round(time.time()-t),ERR); pickle.dump(RD,open(HH+'/reads_check.pkl','wb'))
for k,v in RD.items():
    n=ok=0
    for o,w_,acc,c,run_ in v:
        if c and sum(c.values())>=5: n+=1; md=max(c,key=c.get); ok+=md==w_; print(k,acc,w_,c)
    print(k,'origins',len(v),'with reads',n,'confirmed',ok)

# ---- Check acrR and adeN changes in raw reads, one isolate per lineage

print('kernel holds', [x for x in ('REFS','NBK','IK','chk','cha','NBA','IA','mKm','K','ASk') if x in globals()]); print({k:len(v) for k,v in RD.items()} if 'RD' in globals() else None)

# ---- Assemble the numbers behind the new figure

rngk=np.random.default_rng(5)
def jobsr(nm,ch,NB,IDS,met,sp,j,w,ref=6,nctl=8):
    I,g=comps(ch,NB); by=collections.defaultdict(list); [by[o].append(i) for i,o in zip(I,g)]; S,G,L=REFS[sp]; l=L.loc[j]; a,b=S[l.s-13:l.s],S[l.e:l.e+13]; out=[]
    for o,v in by.items(): out.append((nm,int(o),[(IDS[i],met.biosample_acc.get(IDS[i])) for i in v[:4]],int(w[v[0]]),a,l.u,b))
    ctl=rngk.choice(np.where(w==ref)[0],nctl*3,replace=False)
    for q in range(nctl): out.append((nm+' control',q,[(IDS[i],met.biosample_acc.get(IDS[i])) for i in ctl[q*3:q*3+3]],ref,a,l.u,b))
    return out
mAm=META['ab'].drop_duplicates('asm_acc').set_index('asm_acc'); J_=jobsr('acrR',chk,NBK,IK,mKm,'kp',int(a_.j),wk)+jobsr('adeN',cha,NBA,IA,mAm,'ab',15320,wa); pickle.dump(J_,open(HH+'/rj.pkl','wb')); print(len(J_)); subprocess.Popen(['python3',N+'/src/readconfirm.py',HH+'/rj.pkl',HH+'/rc.pkl'],stdout=open(HH+'/rc.log','w'),stderr=subprocess.STDOUT,start_new_session=True)
wil=lambda k,n:(lambda p,z:((p+z*z/2/n-z*(p*(1-p)/n+z*z/4/n/n)**.5)/(1+z*z/n),(p+z*z/2/n+z*(p*(1-p)/n+z*z/4/n/n)**.5)/(1+z*z/n)))(k/n,1.96)
# duplication and meropenem
ids_ast=mk_.index; y=ASk['meropenem'].map({'R':1.,'NS':1.,'I':0.,'S':0.,'SDD':0.,'DD':0.}).values; rows=[]
for e in ('KPC','NDM','OXA-48','several','none'):
    for k,m in ((True,dup),(False,wt)):
        q=m&(mk_.carb==e).values&~np.isnan(y); R_=int(y[q].sum()); n=int(q.sum()); rows.append((e,k,R_,n,R_/n,*wil(R_,n)))
H={}; H['dup']=pd.DataFrame(rows,columns='enzyme dup R n share low high'.split()); print(H['dup'].round(2).to_string())
lab={'meropenem':'Meropenem','imipenem':'Imipenem','cefepime':'Cefepime','ceftazidime':'Ceftazidime','trimethoprim-sulfamethoxazole':'Trimethoprim–\nsulfamethoxazole','amikacin':'Amikacin','gentamicin':'Gentamicin'}; rows=[]; e_=(mk_.carb!='none').values; bp=pd.factorize(mk_.carb.astype(str)+mk_.bioproject_acc.fillna('na'))[0]
import warnings; warnings.simplefilter('ignore')
for d in lab:
    y=ASk[d].map({'R':1.,'NS':1.,'I':0.,'S':0.,'SDD':0.,'DD':0.}).values; us=~np.isnan(y); T,o,lo,hi,p=strat1(dup,wt,np.nan_to_num(y),us&e_,mk_.carb.values); T2,o2,lo2,hi2,p2=strat1(dup,wt,np.nan_to_num(y),us&e_,bp); f=pairs(dup,wt,np.nan_to_num(y),us,NBo if len(NBo)==len(dup) else NBk,st=pd.factorize(mk_.carb)[0]); rows.append((d,lab[d],o,lo,hi,p,int((us&e_&dup).sum()),int((us&e_&wt).sum()),o2,lo2,hi2,p2,len(f),f.y.mean(),f.c.mean(),signflip(f.y-f.c)))
H['drugs']=pd.DataFrame(rows,columns='drug label OR lo hi p n_dup n_none OR_study lo_study hi_study p_study lineages own relatives p_lineages'.split()); print(H['drugs'].drop(columns='label').to_string())
K['year']=pd.to_numeric(K.collection_date.fillna('').str.extract(r'((?:19|20)\d\d)')[0]); rows=[]
for e in ('KPC','OXA-48','NDM'):
    for y0 in range(2008,2026,2):
        q=K[(K.carb==e)&K.year.between(y0,y0+1)]; n=len(q); r=int(q.dup.sum())
        if n>=50: rows.append((e,y0,y0+1,r,n,r/n,*wil(r,n)))
H['year']=pd.DataFrame(rows,columns='enzyme year mid k n share low high'.split()); print(H['year'].round(2).to_string())
t=K[K.carb!='none']; print('dup any',K.dup.sum(),len(K),'in carbapenemase',t.dup.sum(),len(t),round(t.dup.mean(),3)); cy=K[K.dup].geo_loc_name.fillna('').str.split(':').str[0].str.strip(); cy=cy[~cy.isin(['','missing','not provided','Not Provided'])]; print('countries',cy.nunique()); print('clusters dup',K[K.dup].PDS.nunique(),'all three',{x:int(K[x].sum()) for x in ('GD','TD','D')}, 'n29',int(K.n29.sum()),'KPC among n29',round((K[K.n29].carb=='KPC').mean(),2))

# ---- Collect the figure data and draw the two new figures

H['ab']=RA[(RA.k==1)&RA.u.isin(['A','T'])&(RA.usual==6)][['tag','gene','product','u','usual','pos','loss','gain','nloss','ngain','n','tot']].reset_index(drop=True); H['kp']=RK[(RK.k==1)&RK.u.isin(['G','C'])&(RK.usual==6)][['tag','gene','product','u','usual','pos','loss','gain','nloss','ngain','n','tot']].reset_index(drop=True); print(len(H['ab']),len(H['kp']))
lb={'trimethoprim-sulfamethoxazole':'Trimethoprim–\nsulfamethoxazole','levofloxacin':'Levofloxacin','ciprofloxacin':'Ciprofloxacin','imipenem':'Imipenem','tobramycin':'Tobramycin','gentamicin':'Gentamicin','amikacin':'Amikacin'}
H['adeN']=ADT[ADT.drug.isin(lb)].set_index('drug').loc[list(lb)].reset_index().assign(label=lambda d:d.drug.map(lb)); H['adeN_all']=ADT; print(H['adeN'].round(3).to_string())
H['site']={k:SITE[k][0][['j','kind','s','u','usual','gene','tag','product','where','no','y','c','diff','z','p','padj','q']].reset_index(drop=True) for k in SITE}; H['site_n']={k:(SITE[k][2][0],SITE[k][2][1],SITE[k][3],round(SITE[k][1],2)) for k in SITE}; print(H['site_n'],sum(len(v) for v in H['site'].values()),sum(v[2] for v in H['site_n'].values()),{k:v.p.min() for k,v in H['site'].items()},{k:int((v.p<.05/len(v)).sum()) for k,v in H['site'].items()})
idb,Ob,_,_=load('bp'); mbb=BPA.set_index('asm_acc').loc[idb]; fb=mbb.level.isin(['Complete Genome','Chromosome']).values; ub_,_,_=usual(Ob); rows=[]
def qcrow(lab,w,ref,k,fin): 
    ok=w<250; ch=ok&((w-ref)%(3)!=0) if k==1 else ok&(w!=ref); a,n=int((ch&fin).sum()),int((ok&fin).sum()); b,m=int((ch&~fin).sum()),int((ok&~fin).sum()); return (lab,a,n,a/n,*wil(a,n),b,m,b/m,*wil(b,m),stats.fisher_exact([[a,n-a],[b,m-b]])[1])
for g_,lab in (('tolA','$\\it{B.\\ pertussis\\ tolA}$'),('fhaB','$\\it{B.\\ pertussis\\ fhaB}$')):
    j=RB[RB.gene==g_].sort_values('tot').j.iloc[-1]; rows.append(qcrow(lab,Ob[:,j].astype(int),ub_[j],1,fb))
rows.append(qcrow('$\\it{K.\\ pneumoniae\\ acrR}$',np.where(okk,wk,255),6,1,np.isin(lk,['Complete Genome','Chromosome']))); rows.append(qcrow('$\\it{A.\\ baumannii\\ adeN}$',np.where(oka,wa,255),6,1,np.isin(la,['Complete Genome','Chromosome'])))
H['qc']=pd.DataFrame(rows,columns='label fin_k fin_n fin fin_low fin_high dra_k dra_n dra dra_low dra_high p'.split()); print(H['qc'].drop(columns='label').to_string())
KIT=W0+'/.cache/kit3'; pickle.dump(H,open(KIT+'/inputs/clin/health.pkl','wb')); print(os.path.getsize(KIT+'/inputs/clin/health.pkl')/1e6)
for f in ('Figure_8_porin_and_pump_repressors','Supplementary_Figure_29_further_pathogens'):
    q=subprocess.run([sys.executable,'-W','ignore',f'{KIT}/scripts/{f}.py'],capture_output=True,text=True,env={**os.environ,'PYTHONPATH':KIT,'FIGURE_OUT':KIT+'/final'}); print(f,q.returncode,q.stderr[-500:]); 
    if q.returncode==0: im=Image.open(f'{KIT}/final/{f}.png').convert('RGB'); im.resize((1500,round(im.height*1500/im.width)),Image.LANCZOS).save(f'{W0}/.cache/chk_{f[:12]}.png')
print(open(HH+'/rc.log').read()[-1500:])

# ---- Draw the two new figures

from PIL import Image; Image.MAX_IMAGE_PIXELS=None
def draw(*names):
    for f in names:
        q=subprocess.run([sys.executable,'-W','ignore',f'{KIT}/scripts/{f}.py'],capture_output=True,text=True,env={**os.environ,'PYTHONPATH':KIT,'FIGURE_OUT':KIT+'/final'}); print(f,q.returncode,'' if q.returncode==0 else q.stderr[-700:])
        if q.returncode==0: im=Image.open(f'{KIT}/final/{f}.png').convert('RGB'); im.resize((1560,round(im.height*1560/im.width)),Image.LANCZOS).save(f'{W0}/.cache/chk_{f[:6]}{re.search(r"[0-9]+",f)[0]}.png')
draw('Figure_8_porin_and_pump_repressors','Supplementary_Figure_29_further_pathogens')
print(open(HH+'/rc.log').read()[-900:])

# ---- Fix the layout and look at the read check

f=KIT+'/scripts/Figure_8_porin_and_pump_repressors.py'; s=open(f).read()
s=s.replace("WW,HH=180,170","WW,HH=180,184").replace("a=ax_(4,7,172,56); a.set_xlim(0,172); a.set_ylim(56,0)","a=ax_(4,7,172,59); a.set_xlim(0,172); a.set_ylim(59,0)").replace("b=ax_(24,76,40,37)","b=ax_(24,78,40,37)").replace("c=ax_(113,76,58,37)","c=ax_(113,78,58,37)").replace("ax_(17,127,33,33)","ax_(17,139,33,33)").replace("ax_(70,127,33,33)","ax_(70,139,33,33)").replace("ax_(135,127,30,33)","ax_(135,139,30,33)")
s=re.sub(r"a\.text\(110,4\.2.*\n","",s); s=s.replace("c.set_xlabel('Odds of resistance with the duplication,\\nwithin the same type of carbapenemase')","c.set_xlabel('Odds ratio for resistance with the duplication,\\nwithin the same type of carbapenemase')").replace("bbox_to_anchor=(.2,1.1),ncol=2)\nfinish","bbox_to_anchor=(.2,1.09),ncol=2)\nfinish"); open(f,'w').write(s)
g=KIT+'/scripts/Supplementary_Figure_29_further_pathogens.py'; s=open(g).read(); s=s.replace("b.set_ylim(0,85)","b.set_ylim(-3,88)").replace("fig.text((15+81)/WW,1-55/HH","fig.text((15+81)/WW,1-54/HH"); open(g,'w').write(s)
draw('Figure_8_porin_and_pump_repressors','Supplementary_Figure_29_further_pathogens'); print(subprocess.run(f'tail -n 40 {HH}/rc.log; ps aux|grep -c readconfirm',shell=True,capture_output=True,text=True).stdout)
q=SITE['nm'][0]; print(q[q.gene=='hmbR'][['kind','usual','no','y','c','p']].to_string()); q=SITE['hi'][0]; print(q[q.u.str.len()==4][['kind','gene','u','no','y','c','p']].to_string())
