"""Repeat length and drug resistance in M. tuberculosis (Fig. 6, Supplementary Fig. 26, Supplementary Data 15); needs src/cryptic.py, whocat.py and kin.py, and no earlier script

Analysis steps in the order they were run.
"""
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Check which phenotype datasets are reachable
import os,sys,re,json,time,glob,pickle,shutil,subprocess,collections,urllib.request
import numpy as np,pandas as pd
W0=STR_WORK; N=W0+'/.cache/ncbi'; MS=W0+'/.cache/ms'; AM=W0+'/.cache/amr'; os.makedirs(AM,exist_ok=True)
print(os.getcwd(),shutil.disk_usage('/').free/1e9,os.cpu_count())
def head(u,n=1500,t=25):
    try:
        r=urllib.request.urlopen(urllib.request.Request(u),timeout=t); b=r.read(n); return r.status,r.headers.get('Content-Length'),b[:n]
    except Exception as e: return repr(e)[:300]
for u in ('https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/','https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/reproducibility/data_tables/cryptic-analysis-group/','https://raw.githubusercontent.com/GTB-tbsequencing/mutation-catalogue-2023/main/README.md','https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/','https://www.bv-brc.org/api/genome_amr/?limit(1)&http_accept=application/json'):
    print(u,head(u,3000),'\n')

# ---- List the tuberculosis data files
def ls(u):
    b=urllib.request.urlopen(u,timeout=40).read().decode(); return re.findall(r'href="([^"?/][^"]*)">.*?</a>(?:</td><td align="right">)?\s*([\d-]+ [\d:]+)?\s*(?:</td><td align="right">)?\s*([\d.]+[KMG]?|-)?',b)
C='https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/'
for d in ('reuse/','reproducibility/','reproducibility/data_tables/','reproducibility/data_tables/cryptic-analysis-group/'):
    try: print(d,ls(C+d))
    except Exception as e: print(d,e)
print(urllib.request.urlopen(C+'README',timeout=30).read().decode())
r=urllib.request.urlopen('https://raw.githubusercontent.com/GTB-tbsequencing/mutation-catalogue-2023/main/README.md',timeout=30).read().decode(); print(r[2900:])
print(ls('https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/Data/')[:20])
for u in ('https://api.github.com/repos/GTB-tbsequencing/mutation-catalogue-2023/git/trees/main?recursive=1','https://codeload.github.com/GTB-tbsequencing/mutation-catalogue-2023/tar.gz/refs/heads/main'): print(u,str(head(u,300))[:300])

# ---- Fetch the table of drug concentrations and variant files
def get(u,p=None,t=120,k=4):
    for i in range(k):
        try:
            b=urllib.request.urlopen(u,timeout=t).read(); 
            if p: open(p,'wb').write(b)
            return b
        except Exception as e: err=e; time.sleep(2*(i+1))
    raise err
print(get(C+'reuse/README').decode()); get(C+'reuse/CRyPTIC_reuse_table_20240917.csv',AM+'/reuse.csv')
T=pd.read_csv(AM+'/reuse.csv'); print(T.shape); print(T.iloc[:2].T.to_string())

# ---- Start downloading the variant calls of all isolates
code=r'''
# download the per-isolate variant files of the CRyPTIC compendium and keep position, alleles, filter, read support
import sys,gzip,time,pickle,urllib.request,pandas as pd,threading
from concurrent.futures import ThreadPoolExecutor
AM=sys.argv[1]; NT=int(sys.argv[2]); C='https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/'
T=pd.read_csv(AM+'/reuse.csv'); T=T[T.VCF.notna()]; import os
f=AM+'/calls.pkl'; D=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
todo=[(u,v) for u,v in zip(T.UNIQUEID,T.VCF) if u not in D]; t0=time.time(); lock=threading.Lock(); bad=[]
def one(x):
    u,v=x
    for k in range(6):
        try:
            b=urllib.request.urlopen(C+v.replace('../',''),timeout=60).read(); s=gzip.decompress(b).decode(); break
        except Exception as e: time.sleep(1.5*(k+1)); err=repr(e)[:100]
    else: bad.append((u,err)); return
    out=[]; dep=None
    for l in s.split('\n'):
        if l.startswith('##minosMeanReadDepth'): dep=float(l.split('=')[1])
        if not l or l[0]=='#': continue
        c=l.split('\t'); fm=dict(zip(c[8].split(':'),c[9].split(':'))); g=fm.get('GT','.')
        out.append((int(c[1]),c[3],c[4],c[6],g,fm.get('FRS',''),fm.get('DP','')))
    with lock: D[u]=(dep,out)
def save():
    with lock: d=dict(D)
    pickle.dump(d,open(f+'.t','wb')); os.replace(f+'.t',f)
with ThreadPoolExecutor(NT) as ex:
    fs=[ex.submit(one,x) for x in todo]; n=0; last=time.time()
    for q in fs:
        q.result(); n+=1
        if n%200==0: print(n,len(todo),round(time.time()-t0),len(bad),flush=True)
        if time.time()-last>240: save(); last=time.time()
save(); print('DONE',len(D),len(bad),bad[:5],round(time.time()-t0),flush=True)
'''
open(N+'/src/cryptic.py','w').write(code)
try: PCR
except NameError: PCR=subprocess.Popen(['python3',N+'/src/cryptic.py',AM,'24'],stdout=open(AM+'/dl.log','w'),stderr=subprocess.STDOUT,start_new_session=True)
time.sleep(45); print(open(AM+'/dl.log').read(), os.path.exists(AM+'/who.tar.gz') and os.path.getsize(AM+'/who.tar.gz')/1e6)
M=[c for c in T if c.endswith('_MIC')]; print(T[M].notna().sum().to_dict()); print(T.BDQ_MIC.value_counts().to_dict(),T.CFZ_MIC.value_counts().to_dict()); print(T.UNIQUEID.is_unique,T.VCF.notna().sum())

# ---- Stream the WHO catalogue's raw tables
print(open(AM+'/dl.log').read())
code=r'''
# stream the WHO mutation catalogue repository and keep phenotypes and non-synonymous, non-silent genotype rows
import sys,tarfile,urllib.request,os,time,io,gzip,re
AM=sys.argv[1]; O=AM+'/who'; os.makedirs(O,exist_ok=True); t0=time.time(); tot=0; keep=0
r=urllib.request.urlopen('https://codeload.github.com/GTB-tbsequencing/mutation-catalogue-2023/tar.gz/refs/heads/main',timeout=120)
tf=tarfile.open(fileobj=r,mode='r|gz'); idx=open(O+'/index.tsv','w')
for m in tf:
    if not m.isfile(): continue
    tot+=m.size; idx.write(f'{m.size}\t{m.name}\n'); idx.flush(); n=m.name.split('/',1)[1]
    if '/phenotype' in n or 'full_genotypes' in n or n.endswith('.xlsx'):
        f=tf.extractfile(m); q=O+'/'+re.sub(r'[^A-Za-z0-9._-]+','_',n)[-150:]
        if 'full_genotypes' in n:
            with gzip.open(q+'.gz','wt',compresslevel=4) as g:
                hd=f.readline().decode(); g.write(hd)
                for l in f:
                    if b'synonymous_variant' in l: continue
                    g.write(l.decode())
        elif m.size<2e8: open(q,'wb').write(f.read())
    print(round(time.time()-t0),round(tot/1e6),n[-110:],flush=True)
print('DONE',flush=True)
'''
open(N+'/src/whocat.py','w').write(code)
PW=subprocess.Popen(['python3',N+'/src/whocat.py',AM],stdout=open(AM+'/who.log','w'),stderr=subprocess.STDOUT,start_new_session=True); time.sleep(60); print(open(AM+'/who.log').read()[-1500:]); print(open(AM+'/dl.log').read()); print(subprocess.run(f'du -sh {AM}/*; free -m | head -2',shell=True,capture_output=True,text=True).stdout)

# ---- Map repeats in the reference genome
b=get('https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.fna.gz',AM+'/ref.fna.gz'); get('https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.gff.gz',AM+'/ref.gff.gz')
REF=''.join(gzip.open(AM+'/ref.fna.gz','rt').read().split('\n')[1:]); print(len(REF))
G=[]
for l in gzip.open(AM+'/ref.gff.gz','rt'):
    if l[0]=='#': continue
    c=l.rstrip().split('\t'); a=dict(x.split('=',1) for x in c[8].split(';') if '=' in x)
    if c[2] in('gene','pseudogene'): G.append((int(c[3]),int(c[4]),c[6],a.get('locus_tag'),a.get('gene',a.get('locus_tag')),a.get('gene_biotype'),''))
G=pd.DataFrame(G,columns='s e st tag gene bt prod'.split()); 
pr={}
for l in gzip.open(AM+'/ref.gff.gz','rt'):
    c=l.rstrip().split('\t')
    if len(c)>8 and c[2]=='CDS': a=dict(x.split('=',1) for x in c[8].split(';') if '=' in x); pr[a.get('locus_tag')]=a.get('product')
G['prod']=G.tag.map(pr); print(len(G),G[G.gene.isin(['mmpR5','glpK','Rv0678'])|G.tag.isin(['Rv0678','Rv3696c'])].to_string())
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
# short tandem repeats: homopolymers of at least 5 bp, units of 2-9 bp with at least 3 copies
loci=[]
for k in range(1,10):
    for m in re.finditer(r'(?=(([ACGT]{%d})\2{%d,}))'%(k,4 if k==1 else 2),REF):
        s,L,u=m.start(),len(m[1]),m[2]
        if any(k%j==0 and u==u[:j]*(k//j) for j in range(1,k)): continue
        loci.append((s,s+L,k,u,L//k))
L_=pd.DataFrame(loci,columns='s e k u n'.split()); 
# keep the first start of each run
L_=L_.sort_values(['k','s']); keep=[]; last={}
for r in L_.itertuples():
    if last.get(r.k,(-1,-1))[1]>r.s and last[r.k][0]<=r.s and r.e<=last[r.k][1]+r.k-1: continue
    keep.append(r.Index); last[r.k]=(r.s,r.e)
L_=L_.loc[keep].sort_values('s').reset_index(drop=True); print(L_.groupby('k').n.describe()[['count','max']]); print(L_[L_.k==1].n.value_counts().to_dict())
r=G[G.tag=='Rv0678'].iloc[0]; print(L_[(L_.s<r.e)&(L_.e>r.s-1)]); print(REF[r.s-1:r.e][185:205]); r=G[G.tag=='Rv3696c'].iloc[0]; print(L_[(L_.s<r.e)&(L_.e>r.s-1)].to_string())
print(open(AM+'/dl.log').read()[-60:],open(AM+'/who.log').read()[-1200:])

# ---- Read the WHO phenotype and genotype tables
WF=sorted(os.listdir(AM+'/who')); print(len(WF)); gf={}; ph={}
for f in WF:
    m=re.search(r'full_genotypes_drug_name_(.+?)_tier_(\d)',f)
    if m: gf.setdefault((m[1],int(m[2])),[]).append(f)
    m=re.search(r'phenotypes_drug_name_(.+?)_run',f)
    if m: ph.setdefault(m[1],[]).append(f)
print({k:len(v) for k,v in gf.items()}); print({k:len(v) for k,v in ph.items()}); print([f for f in WF if 'full_gen' not in f and 'phenotypes_drug' not in f])
PH={d:pd.concat([pd.read_csv(AM+'/who/'+f) for f in v]) for d,v in ph.items()}
for d in PH: print(d,len(PH[d]),PH[d].sample_id.nunique(),PH[d].groupby(['phenotypic_category','phenotype']).size().to_dict())
g=pd.read_csv(AM+'/who/'+gf[('Bedaquiline',1)][0]); print(g.head(3).to_string()); x=g[(g.resolved_symbol=='Rv0678')]; print(x.groupby(['variant_category','predicted_effect','position']).size().sort_values(ascending=False).head(15).to_string()); print(open(AM+'/dl.log').read()[-40:])

# ---- Read the catalogue's coordinates and check the download
X=pd.ExcelFile(AM+'/who/Final_Result_Files_WHO-UCN-TB-2023.7-eng.xlsx'); print(X.sheet_names)
for s_ in X.sheet_names:
    d_=X.parse(s_,nrows=4,header=None); print(s_,d_.shape); print(d_.iloc[:4,:14].to_string()[:900])
x=x.copy(); print(x[x.variant_category=='p.Ile67fs'].groupby('position')['max(af)'].describe())
print(subprocess.run(f'date; tail -2 {AM}/dl.log; ls -la {AM}/calls.pkl; ps aux | grep cryptic | head -3',shell=True,capture_output=True,text=True).stdout)

# ---- Restart the download with compact storage and read the catalogue
subprocess.run(['pkill','-f','src/cryptic.py']); code=open(N+'/src/cryptic.py').read()
code=code.replace("out.append((int(c[1]),c[3],c[4],c[6],g,fm.get('FRS',''),fm.get('DP','')))","out.append('\\t'.join((c[1],c[3],c[4],c[6],g,fm.get('FRS',''),fm.get('DP',''))))").replace("with lock: D[u]=(dep,out)","z=zlib.compress('\\n'.join(out).encode(),6)\n    with lock: D[u]=(dep,z)").replace('import sys,gzip,','import sys,gzip,zlib,').replace('timeout=60','timeout=25').replace('>240','>60')
open(N+'/src/cryptic.py','w').write(code); subprocess.Popen(['python3',N+'/src/cryptic.py',AM,'32'],stdout=open(AM+'/dl.log','w'),stderr=subprocess.STDOUT,start_new_session=True)
GC=X.parse('Genomic_coordinates'); print(len(GC)); print(GC[GC.variant.isin(['Rv0678_p.Ile67fs'])].to_string())
MC=pd.read_excel(X,'Catalogue_master_file',header=2); print(MC.columns.tolist()[:60]); gc_=[c for c in MC if 'grading' in str(c).lower() or 'GRADING' in str(c)]; print(gc_); print(MC[MC.variant.astype(str).str.contains('Rv0678')&MC.effect.isin(['frameshift','LoF'])].iloc[:8,[0,3,4,5,11,12]].to_string())
print(open(AM+'/dl.log').read()[-100:])

# ---- Compare repeat frameshifts with other frameshifts in resistance genes
from bisect import bisect_right
LR=L_[(L_.k==1)|(L_.n>=3)].reset_index(drop=True)
# map: a left-aligned indel (pos=anchor base, 1-based) that adds or removes whole units of a repeat
byanchor=collections.defaultdict(list)
for r in LR.itertuples(): byanchor[r.s].append(r)       # anchor base is 1-based position s (0-based s-1)
def leftalign(p,ref,alt):
    # p 1-based; trims and left-aligns an indel; returns (p,ref,alt)
    while len(ref)>0 and len(alt)>0 and ref[-1]==alt[-1] and (len(ref)>1 or len(alt)>1):
        ref=ref[:-1]; alt=alt[:-1]
        if not ref or not alt: p-=1; b=REF[p-1]; ref=b+ref; alt=b+alt
        if p<2: break
    while len(ref)>1 and len(alt)>1 and ref[0]==alt[0]: ref=ref[1:]; alt=alt[1:]; p+=1
    return p,ref,alt
def strchange(p,ref,alt):
    # returns (locus start, k, unit, units in reference, change in units) or None
    p,ref,alt=leftalign(p,ref,alt)
    if len(ref)==len(alt) or ref[0]!=alt[0] or min(len(ref),len(alt))!=1: return None
    seg=(alt if len(alt)>len(ref) else ref)[1:]; sg=1 if len(alt)>len(ref) else -1
    best=None
    for r in byanchor.get(p,[]):
        if len(seg)%r.k==0 and seg==(r.u*(len(seg)//r.k)) and len(seg)//r.k<=(r.n if sg<0 else 99):
            if best is None or r.k<best[1]: best=(r.s,r.k,r.u,r.n,sg*(len(seg)//r.k))
    return best
print(strchange(779181,'C','CG'),strchange(779186,'GG','G'),strchange(779181,'CG','C'),strchange(779186,'GGATCAGCACCAAT','G'))
GC.columns=['v','ch','p','ref','alt']; GI=GC[(GC.ref.str.len()!=GC.alt.str.len())&GC.ref.notna()&GC.alt.notna()].copy()
GI['sc']=[strchange(int(p),r,a) for p,r,a in zip(GI.p,GI.ref,GI.alt)]; vpos=collections.defaultdict(list)
for v,p,sc in zip(GI.v,GI.p,GI.sc): vpos[(v,int(p))].append(sc)
DR={'Bedaquiline':['Rv0678','pepQ','atpE'],'Clofazimine':['Rv0678','pepQ'],'Ethionamide':['ethA'],'Pyrazinamide':['pncA'],'Streptomycin':['gid'],'Capreomycin':['tlyA'],'Isoniazid':['katG'],'Delamanid':['ddn','fgd1','fbiA','fbiB','fbiC','Rv2983']}
rows=[];keepW={}
for d,gs in DR.items():
    P=PH[d]; cc=set(P[P.phenotypic_category=='CC'].sample_id); Q=P[P.phenotypic_category.isin(['WHO','ALL'])].copy(); Q['o']=(Q.phenotypic_category!='WHO'); Q=Q.sort_values('o').drop_duplicates('sample_id'); Q['ind']=~Q.sample_id.isin(cc); y=(Q.set_index('sample_id').phenotype=='R')
    g=pd.concat([pd.read_csv(AM+'/who/'+f) for f in gf[(d,1)]+gf.get((d,2),[])]); g=g.rename(columns={'max(af)':'af'})
    for gene in gs:
        x=g[g.resolved_symbol==gene].copy()
        if not len(x): continue
        x['v']=gene+'_'+x.variant_category; 
        def st(v,ps):
            z=[s for p in str(ps).split(';') for s in vpos.get((v,int(float(p))),[])]; z=[s for s in z if s]; 
            return z or None
        ind=x.predicted_effect.isin(['frameshift']); x['str']=[st(v,p) if i else None for v,p,i in zip(x.v,x.position,ind)]
        hi=x.af>=.75; cod=x[~x.predicted_effect.isin(['upstream_gene_variant','synonymous_variant','non_coding_transcript_exon_variant'])]
        anyv=set(cod.sample_id); S1=set(x[ind&hi&x['str'].notna()].sample_id); F=set(x[ind&hi].sample_id)-S1; Mi=set(x[(x.predicted_effect=='missense_variant')&hi].sample_id)-S1-F
        for setn,idx in (('independent',Q[Q.ind].sample_id),('all',Q.sample_id)):
            idx=set(idx)
            for nm,s in (('no variant',idx-anyv),('repeat frameshift',S1),('other frameshift',F),('missense',Mi)):
                s=[i for i in s if i in idx]; rows.append((d,gene,setn,nm,len(s),int(y.loc[s].sum()) if s else 0))
        keepW[(d,gene)]=(x[ind&hi],y,cc)
WT=pd.DataFrame(rows,columns='drug gene set group n R'.split()); WT['pct']=(100*WT.R/WT.n).round(1); print(WT[WT.set=='independent'].pivot_table(index=['drug','gene'],columns='group',values=['n','pct']).to_string()); print(open(AM+'/dl.log').read()[-60:])

# ---- Extract repeat length changes and SNPs from all isolates
r=subprocess.run(['python3',N+'/src/cryptic.py',AM,'8'],capture_output=True,text=True); print(r.stdout[-200:])
import zlib
D=pickle.load(open(AM+'/calls.pkl','rb')); T=T[T.UNIQUEID.isin(D)].reset_index(drop=True); t0=time.time()
snp={}; SI=[];SP=[]; IND=[]; ic={}; GTs=collections.Counter(); FL=collections.Counter()
for i,u in enumerate(T.UNIQUEID):
    row=[]
    for l in zlib.decompress(D[u][1]).decode().split('\n'):
        if not l: continue
        p,ref,alt,fi,gt,frs,dp=l.split('\t'); 
        if i<300: GTs[gt]+=1; FL[fi]+=1
        a=gt.split('/')
        if fi!='PASS' or len(a)!=2 or a[0]!=a[1] or a[0] in '0.': continue
        al=alt.split(',')[int(a[0])-1]; p=int(p)
        if len(al)==len(ref):
            for j in range(len(ref)):
                if ref[j]!=al[j]:
                    key=((p+j)<<2)|'ACGT'.index(al[j]); q=snp.get(key)
                    if q is None: q=snp[key]=len(snp)
                    row.append(q)
        else:
            key=(p,ref,al); q=ic.get(key)
            if q is None: q=ic[key]=leftalign(p,ref,al)
            IND.append((i,)+q)
    SI.append(np.full(len(row),i,np.int32)); SP.append(np.array(row,np.int32))
print(round(time.time()-t0),len(snp),sum(map(len,SP)),len(IND),GTs,FL)
IND=pd.DataFrame(IND,columns='i p ref alt'.split()).drop_duplicates(); u_=IND[['p','ref','alt']].drop_duplicates(); u_['sc']=[strchange(*x) for x in u_.itertuples(index=False)]
IND=IND.merge(u_,on=['p','ref','alt']); IND['is']=IND.sc.notna(); print(len(IND),IND['is'].mean(),u_.shape)
from scipy import sparse
SM=sparse.csr_matrix((np.ones(sum(map(len,SP)),np.float32),(np.concatenate(SI),np.concatenate(SP))),shape=(len(T),len(snp))); SM.data[:]=1; spos=np.array([k>>2 for k in sorted(snp,key=snp.get)])
sparse.save_npz(AM+'/snps.npz',SM); pickle.dump((T.UNIQUEID.tolist(),IND,spos,LR),open(AM+'/ind.pkl','wb')); os.remove(AM+'/who/index.tsv') if False else None
x=IND[(IND.p==779181)]; print(x.groupby(['ref','alt']).size())
x=IND[IND['is']]; z=x.groupby('p').i.nunique().sort_values(ascending=False); print(len(z)); 
gs_=G.s.values
def gene_at(p):
    j=bisect_right(gs_,p)-1; 
    for q in (j,j-1):
        if q>=0 and G.s[q]<=p<=G.e[q]: return G.gene[q]
    return '-'
for p,n in z.head(40).items(): q=byanchor[p][0]; print(p,gene_at(p+1),q.u,q.n,n,x[x.p==p].sc.map(lambda s:s[4]).value_counts().to_dict())

# ---- Compute genetic distances between all isolates
def mic(v):
    v=str(v)
    if v=='nan': return np.nan
    if v[0]=='<': return float(v.lstrip('<='))
    if v[0]=='>': return 2*float(v.lstrip('>='))
    return float(v)
drugs=[c[:-4] for c in T if c.endswith('_MIC')]; Y=pd.DataFrame({d:np.log2(T[d+'_MIC'].map(mic)) for d in drugs})
FLO={d:np.log2(T[d+'_MIC'].dropna().astype(str)[lambda s:s.str.startswith('<')].map(mic)).max() for d in drugs}
for d in drugs: Y[d]=Y[d].clip(lower=FLO[d])
print({d:(round(2**FLO[d],3),int((Y[d]<=FLO[d]).sum())) for d in drugs})
# distances: number of SNPs that differ, sites seen in at least two isolates, outside sites with many calls lost to masking
t0=time.time(); cnt=np.asarray(SM.sum(0)).ravel(); n=len(T); u=cnt>=2; A=SM[:,u].tocsc(); c2=cnt[u]; com=c2>300; print(u.sum(),com.sum())
XX=(A[:,~com]@A[:,~com].T).toarray().astype(np.float32); print(round(time.time()-t0))
Ac=A[:,com]; 
for s in range(0,Ac.shape[1],1500): B_=Ac[:,s:s+1500].toarray(); XX+=B_@B_.T
dg=np.diag(XX).copy(); DM=(dg[:,None]+dg[None,:]-2*XX); np.fill_diagonal(DM,1e9); print(round(time.time()-t0),np.percentile(DM.min(1),[0,10,25,50,75,90]),np.percentile(DM[::50,::50][DM[::50,::50]<1e8],[5,50,95]))
np.save(AM+'/dm.npy',DM.astype(np.int32)); print(subprocess.run('free -m|head -2',shell=True,capture_output=True,text=True).stdout)

# ---- Compare drug concentrations with closest relatives for the Rv0678 repeat
np.save(AM+'/xx.npy',XX.astype(np.float32)); 
code='''
import numpy as np,scipy.linalg as sl,sys,time
A=sys.argv[1]; t=time.time(); K=np.load(A+'/xx.npy').astype(np.float64 if False else np.float32); m=K.mean(0); K-=m[None,:]; K-=m[:,None]; K+=m.mean(); K/=np.trace(K)/len(K); print('start',flush=True)
w,U=sl.eigh(K,driver='evd',overwrite_a=True,check_finite=False); np.save(A+'/w.npy',w); np.save(A+'/U.npy',U.astype(np.float32)); print('done',round(time.time()-t),flush=True)
'''
open(N+'/src/kin.py','w').write(code); PK=subprocess.Popen(['python3',N+'/src/kin.py',AM],stdout=open(AM+'/kin.log','w'),stderr=subprocess.STDOUT)
# variants in Rv0678 and other genes of the same efflux system
def rng(tag): r=G[(G.tag==tag)|(G.gene==tag)].iloc[0]; return r.s,r.e,r.st
CODE=dict(zip([a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
sk=np.array(sorted(snp,key=snp.get)); AL=np.array(list('ACGT'))[sk&3]
def nonsyn(tag):
    s,e,st=rng(tag); out=[]
    for j in np.flatnonzero((spos>=s)&(spos<=e)):
        p=spos[j]; k=(p-s)//3 if st=='+' else (e-p)//3
        cs=s+3*k if st=='+' else e-3*k-2; c=list(REF[cs-1:cs+2]); w0=''.join(c); c[p-cs]=AL[j]; w1=''.join(c)
        if st=='-': w0,w1=rc(w0),rc(w1)
        a,b=CODE[w0],CODE[w1]
        if a!=b: out.append((j,a+str(k+1)+b,b=='*'))
    return out
SMc=SM.tocsc()
def carriers(tag,stop=False): return {nm:set(SMc[:,j].nonzero()[0]) for j,nm,s in nonsyn(tag) if (s or not stop)}
def indels(tag):
    s,e,_=rng(tag); return IND[(IND.p>=s-1)&(IND.p<=e)]
R=indels('Rv0678'); tr=R[R.p==779181]; EXP=set(tr[tr.alt.str.len()>1].i); CON=set(tr[tr.ref.str.len()>1].i); OTH=set(R[~R.i.isin(EXP|CON)&((R.ref.str.len()-R.alt.str.len())%3!=0)].i); INF=set(R[((R.ref.str.len()-R.alt.str.len())%3==0)].i)
ms=carriers('Rv0678'); MIS=set().union(*ms.values())-EXP-CON-OTH; 
pro=set(IND[(IND.p>=778905)&(IND.p<778990)].i)|set(SMc[:,(spos>=778905)&(spos<778990)].nonzero()[0]); ATP=set().union(*[v for v in carriers('atpE').values()]) if True else set(); PEP=set(indels('pepQ').i)|set().union(*carriers('pepQ').values())
print(len(EXP),len(CON),len(OTH),len(INF),len(MIS),len(pro),len(ATP),len(PEP),{k:len(v) for k,v in sorted(ms.items(),key=lambda a:-len(a[1]))[:10]})
anyv=EXP|CON|OTH|INF|MIS|set().union(*ms.values()); WTs=np.array(sorted(set(range(n))-anyv-ATP-PEP))
for d in ('BDQ','CFZ'):
    print(d,{k:(len(v),round(float(np.nanmedian(2**Y[d].values[sorted(v)])),3),[round(float(q),3) for q in np.nanpercentile(2**Y[d].values[sorted(v)],[25,75])], round(float((T[d+'_BINARY_PHENOTYPE'].iloc[sorted(v)]=='R').mean()*100),1)) for k,v in dict(wt=WTs.tolist(),exp=EXP,con=CON,other=OTH,mis=MIS).items()})
def pairs(S,ctrl,d,m=5,maxd=None):
    y=Y[d].values; ctrl=np.array(sorted(ctrl)); ctrl=ctrl[~np.isnan(y[ctrl])]; o=[]
    for i in sorted(S):
        if np.isnan(y[i]): continue
        dd=DM[i,ctrl]; j=np.argsort(dd)[:m]; o.append((i,y[i],y[ctrl[j]].mean(),np.median(dd[j])))
    return pd.DataFrame(o,columns='i y yc dist'.split())
def orig(S,m=None):
    # number of separate origins: carriers join when they are closer to each other than either is to the nearest isolate without the change
    S=sorted(S); non=np.array(sorted(set(range(n))-set(S))); mn=DM[np.ix_(S,non)].min(1); par=list(range(len(S)))
    def f(a):
        while par[a]!=a: a=par[a]
        return a
    for a in range(len(S)):
        for b in range(a):
            if DM[S[a],S[b]]<=min(mn[a],mn[b]): par[f(a)]=f(b)
    return np.array([f(a) for a in range(len(S))]),S
for nm,S in (('expansion',EXP),('contraction',CON),('other fs',OTH)):
    g_,_=orig(S); print(nm,len(S),'origins',len(set(g_)))
    for d in drugs:
        P=pairs(S,WTs,d); P['g']=g_[[sorted(S).index(i) for i in P.i]]; dd=(P.y-P.yc).groupby(P.g).mean().values; w=stats.wilcoxon(dd).pvalue if len(dd)>5 and dd.any() else np.nan if 'stats' in globals() else np.nan
        print('  ',d,round(2**(P.y-P.yc).mean(),2),round(2**dd.mean(),2),P.dist.median(),len(dd),w) if d in('BDQ','CFZ','LZD','INH','RIF','DLM') else None

# ---- Test whether loss of the efflux pump masks the repeat's effect
from scipy import stats
for tag in ('Rv0676c','Rv0677c'):
    r=indels(tag); r=r[((r.ref.str.len()-r.alt.str.len())%3!=0)]; print(tag,r.groupby(['p','ref','alt']).agg(n=('i','nunique'),st=('sc','first'),inEXP=('i',lambda s:len(set(s)&EXP)),inCON=('i',lambda s:len(set(s)&CON))).sort_values('n',ascending=False).head(12).to_string())
    print({k:(len(v),len(v&EXP),len(v&CON),len(v&OTH)) for k,v in carriers(tag,True).items()})
def lof(tag): r=indels(tag); r=r[((r.ref.str.len()-r.alt.str.len())%3!=0)]; return set(r.i)|set().union(*carriers(tag,True).values()) if carriers(tag,True) else set(r.i)
PUMP=lof('Rv0676c')|lof('Rv0677c'); print('pump lost',len(PUMP))
FS=EXP|CON|OTH; STOP=set().union(*carriers('Rv0678',True).values()) if carriers('Rv0678',True) else set()
for d in ('BDQ','CFZ'):
    v=2**Y[d].values; f=lambda S:(len(S),round(float(np.nanmedian(v[sorted(S)])),3) if S else None,round(float((T[d+'_BINARY_PHENOTYPE'].iloc[sorted(S)]=='R').mean()*100),1) if S else None)
    print(d,{k:f(S) for k,S in {'wt,pump ok':set(WTs)-PUMP,'wt,pump lost':set(WTs)&PUMP,'exp ok':EXP-PUMP,'exp lost':EXP&PUMP,'con ok':CON-PUMP,'con lost':CON&PUMP,'oth ok':OTH-PUMP,'oth lost':OTH&PUMP,'mis ok':MIS-PUMP}.items()})
print(open(AM+'/kin.log').read()); print(T.iloc[sorted(EXP)][['UNIQUEID','BDQ_MIC','CFZ_MIC']].assign(p=[i in PUMP for i in sorted(EXP)]).to_string())

# ---- Define known resistance mutations as covariates
while PK.poll() is None: time.sleep(2)
print(open(AM+'/kin.log').read())
w=np.load(AM+'/w.npy').astype(float); U=np.load(AM+'/U.npy'); w=np.clip(w,0,None); print(w[-5:],w.sum())
# resistance variants with WHO grade 1 or 2 that are not repeat length changes, as covariates (one per drug)
MC['g']=MC['FINAL CONFIDENCE GRADING'].astype(str); dm=dict(AMI='Amikacin',BDQ='Bedaquiline',CFZ='Clofazimine',DLM='Delamanid',EMB='Ethambutol',ETH='Ethionamide',INH='Isoniazid',KAN='Kanamycin',LEV='Levofloxacin',LZD='Linezolid',MXF='Moxifloxacin',RIF='Rifampicin'); print(MC.g.value_counts().to_dict())
GCd=collections.defaultdict(list)
for v,p,r,a in zip(GC.v,GC.p,GC.ref.astype(str),GC.alt.astype(str)): GCd[v].append((int(p),r,a))
sset={(k>>2,'ACGT'[k&3]):j for k,j in snp.items()}; iset=collections.defaultdict(set)
for i,p,r,a in zip(IND.i,IND.p,IND.ref,IND.alt): iset[(p,r,a)].add(i)
def carr(v):
    out=set()
    for p,r,a in GCd.get(v,[]):
        if len(r)==len(a):
            js=[sset.get((p+q,a[q])) for q in range(len(r)) if r[q]!=a[q]]
            if js and all(j is not None for j in js):
                s_=set(SMc[:,js[0]].nonzero()[0]); [s_:=s_&set(SMc[:,j].nonzero()[0]) for j in js[1:]]; out|=s_
        else:
            q=leftalign(p,r,a)
            if strchange(*q) is None: out|=iset.get(q,set())
    return out
COV=np.zeros((n,len(dm)),np.float32); LoFg={'ETH':['ethA'],'INH':['katG'],'BDQ':['Rv0678','pepQ'],'CFZ':['Rv0678','pepQ'],'DLM':['ddn','fgd1','fbiA','fbiB','fbiC']}
gname=dict(gid='Rv3919c',katG='Rv1908c',ethA='Rv3854c',pncA='Rv2043c',tlyA='Rv1694',pepQ='Rv2535c',ddn='Rv3547',fgd1='Rv0407',fbiA='Rv3261',fbiB='Rv3262',fbiC='Rv1173',Rv0678='Rv0678')
def lofns(tag):
    r=indels(tag); r=r[((r.ref.str.len()-r.alt.str.len())%3!=0)&~r['is']]; s_=set(r.i); [s_:=s_|v for v in carriers(tag,True).values()]; return s_
for j,(a,b) in enumerate(dm.items()):
    s_=set(); 
    for v in MC[(MC.drug==b)&MC.g.str.match(r'^[12]\)')].variant: s_|=carr(v)
    for q in LoFg.get(a,[]): s_|=lofns(gname[q])
    COV[sorted(s_),j]=1
print(dict(zip(dm,COV.sum(0))))
for a in dm: v=COV[:,list(dm).index(a)]>0; print(a,'predicted R among R',round(v[(T[a+'_BINARY_PHENOTYPE']=='R').values].mean(),2),'among S',round(v[(T[a+'_BINARY_PHENOTYPE']=='S').values].mean(),3))

# ---- Scan all repeat loci against the concentrations of 13 drugs
cov_names=[a for a in dm if a!='MXF']; C0=np.hstack([np.ones((n,1),np.float32),COV[:,[list(dm).index(a) for a in cov_names]],pl]); UtC=(U.T@C0).astype(float); lmm.__defaults__=(UtC,)+lmm.__defaults__[1:]
t0=time.time(); RS=[]
for d in drugs:
    h,be,se,p=lmm(Y[d].values,UX); q=CO.copy(); q['drug']=d; q['b']=be; q['se']=se; q['p']=p; RS.append(q); print(d,'h2',round(h,2),'lambda',round(np.median((be/se)[CO.change=='any']**2)/.4549,2))
RS=pd.concat(RS,ignore_index=True); RS.to_pickle(AM+'/scan.pkl'); print(round(time.time()-t0)); thr=.05/len(RS); print(thr); print(RS[RS.p<thr].sort_values('p').head(70).assign(fold=lambda t:(2**t.b).round(2)).drop(columns=['b','se']).to_string())

# ---- Compare carriers with close relatives and count independent origins
def cset(pos,k,ch):
    v=np.zeros(n,int); q=x[(x['loc']==(pos-0,k))]; v[q.i.values]=q.dl.values; md=collections.Counter(v.tolist()).most_common(1)[0][0]; v=v-md
    return set(np.flatnonzero(v!=0 if ch=='any' else v>0 if ch=='longer' else v<0)),v
top=RS[RS.p<thr].drop_duplicates(['pos','k','change']); 
for r in top.itertuples():
    S,v=cset(r.pos,r.k,r.change); g_,_=orig(S); print(r.pos,r.gene,r.change,len(S),'origins',len(set(g_)))
print(RS[(RS.gene=='glpK')&(RS.pos==4139183)].assign(fold=lambda t:(2**t.b).round(2)).pivot_table(index='drug',columns='change',values=['fold','p']).to_string())
GLP,gv=cset(4139183,1,'any'); print(collections.Counter(gv.tolist())); print({d:round(float(COV[sorted(GLP),j].mean()),2) for j,d in enumerate(dm)},{d:round(float(COV[:,j].mean()),2) for j,d in enumerate(dm)})
# Rv0678, matched pairs against the five closest relatives without a change in the gene or loss of the pump, one value per origin
rng_=np.random.default_rng(5); res=[]
base=set(WTs)-PUMP; 
for nm,S,ct in (('longer, pump intact',EXP-PUMP,base),('shorter, pump intact',CON-PUMP,base),('other frameshift, pump intact',OTH-PUMP,base),('longer, pump lost',EXP&PUMP,set(WTs)&PUMP),('longer, pump lost, against intact',EXP&PUMP,base),('pump lost, gene intact',set(WTs)&PUMP,base)):
    g_,s_=orig(S); gm=dict(zip(s_,g_))
    for d in ('BDQ','CFZ','LZD','INH','LEV','RIF','DLM','EMB','AMI'):
        P=pairs(S,ct,d); P['g']=P.i.map(gm); dd=(P.y-P.yc).groupby(P.g).mean().values; bs=[rng_.choice(dd,len(dd)).mean() for _ in range(4000)]
        res.append((nm,d,len(P),len(dd),2**dd.mean(),2**np.percentile(bs,2.5),2**np.percentile(bs,97.5),stats.wilcoxon(dd).pvalue if len(dd)>=5 and np.any(dd!=0) else np.nan,P.dist.median()))
PR=pd.DataFrame(res,columns='group drug isolates origins fold low high p snps'.split()); print(PR.round(4).to_string())

# ---- Test reading frame, direction and drug specificity
GF={i for i in GLP if gv[i]%3!=0}; GI3={i for i in GLP if gv[i]%3==0}; GL=lofns('Rv3696c')-GLP; gm_=carriers('Rv3696c'); GM={}; 
STRi=(EXP|CON)-PUMP; ALLl=(EXP|CON|OTH)
sets=collections.OrderedDict([('Rv0678 repeat, pump intact',STRi),('Rv0678 repeat longer, pump intact',EXP-PUMP),('Rv0678 repeat shorter, pump intact',CON-PUMP),('Rv0678 other frameshift, pump intact',OTH-PUMP),('Rv0678 repeat, pump lost',(EXP|CON)&PUMP),('glpK repeat, frame shifted',GF),('glpK repeat, frame kept',GI3),('glpK other loss of function',GL)])
print({k:(len(v),len(set(orig(v)[0]))) for k,v in sets.items()})
Xs=np.zeros((n,len(sets)),np.float32)
for j,v in enumerate(sets.values()): Xs[sorted(v),j]=1
def cov2(extra):
    c=COV.copy(); 
    for a in ('BDQ','CFZ'): c[sorted(OTH|CON|EXP),list(dm).index(a)]=0
    return np.hstack([np.ones((n,1),np.float32),c[:,[list(dm).index(a) for a in cov_names]],pl]+extra)
o=[]
for grp,oth in ((['Rv0678 repeat, pump intact','Rv0678 other frameshift, pump intact','Rv0678 repeat, pump lost'],None),(['Rv0678 repeat longer, pump intact','Rv0678 repeat shorter, pump intact','Rv0678 other frameshift, pump intact','Rv0678 repeat, pump lost'],None),(['glpK repeat, frame shifted','glpK repeat, frame kept','glpK other loss of function'],None)):
    ks=list(sets); 
    for g_ in grp:
        ex=[Xs[:,[ks.index(h)]] for h in grp if h!=g_]; Uc=(U.T@cov2(ex)).astype(float); ux=(U.T@Xs[:,[ks.index(g_)]]).astype(float)
        for d in drugs: h,be,se,p=lmm(Y[d].values,ux,Uc); o.append((g_,len(sets[g_]),d,2**be[0],2**(be[0]-1.96*se[0]),2**(be[0]+1.96*se[0]),p[0]))
LM=pd.DataFrame(o,columns='group isolates drug fold low high p'.split()).drop_duplicates(['group','drug']); print(LM[LM.group.str.contains('Rv0678')&LM.drug.isin(['BDQ','CFZ'])].round(3).to_string()); print(LM.pivot(index='drug',columns='group',values='fold').round(2).to_string()); print(LM.pivot(index='drug',columns='group',values='p').map(lambda v:f'{v:.1e}').to_string())
for g_,ct in (('glpK repeat, frame shifted',set(range(n))-GLP-GL),('glpK repeat, frame kept',set(range(n))-GLP-GL)):
    for d in ('EMB','KAN','RIF','INH','ETH','AMI','MXF','LZD'):
        S=sets[g_]; ga,sa=orig(S); P=pairs(S,ct,d); P['g']=P.i.map(dict(zip(sa,ga))); dd=(P.y-P.yc).groupby(P.g).mean().values; print(g_,d,len(dd),round(2**dd.mean(),2),stats.wilcoxon(dd).pvalue,P.dist.median())

# ---- Replicate in independent isolates and measure how often the tract mutates
# WHO independent isolates: pump status, and counts by group
g=pd.concat([pd.read_csv(AM+'/who/'+f) for f in gf[('Bedaquiline',1)]+gf[('Bedaquiline',2)]]).rename(columns={'max(af)':'af'}); print(g.resolved_symbol.value_counts().to_dict())
LOFE=['frameshift','stop_gained','feature_ablation','start_lost']; pw=set(g[g.resolved_symbol.isin(['mmpL5','mmpS5'])&g.predicted_effect.isin(LOFE)&(g.af>=.75)].sample_id)
xw=g[(g.resolved_symbol=='Rv0678')]; tr_=set(xw[(xw.variant_category=='p.Ile67fs')&(xw.af>=.75)].sample_id); trlow=set(xw[(xw.variant_category=='p.Ile67fs')&(xw.af<.75)].sample_id); of=set(xw[(xw.predicted_effect=='frameshift')&(xw.af>=.75)].sample_id)-tr_; anyw=set(xw[~xw.predicted_effect.isin(['upstream_gene_variant','synonymous_variant'])].sample_id)
def ph1(d):
    P=PH[d]; cc=set(P[P.phenotypic_category=='CC'].sample_id); Q=P[P.phenotypic_category.isin(['WHO','ALL'])].copy(); Q['o']=(Q.phenotypic_category!='WHO'); Q=Q.sort_values('o').drop_duplicates('sample_id'); return Q.set_index('sample_id').phenotype=='R',cc
RW=[]
for d in ('Bedaquiline','Clofazimine'):
    y,cc=ph1(d)
    for lab,S in (('no variant, pump intact',set(y.index)-anyw-pw),('no variant, pump lost',(set(y.index)-anyw)&pw),('repeat, pump intact',tr_-pw),('repeat, pump lost',tr_&pw),('repeat, mixed (<75% of reads)',trlow-pw),('other frameshift, pump intact',of-pw),('other frameshift, pump lost',of&pw)):
        s=[i for i in S if i in y.index and i not in cc]; k=int(y.loc[s].sum()); nn=len(s); lo,hi=stats.binomtest(k,nn).proportion_ci(method='wilson') if nn else (np.nan,)*2; RW.append((d,lab,nn,k,k/nn if nn else np.nan,lo,hi))
RW=pd.DataFrame(RW,columns='drug group n R share low high'.split()); print(RW.round(3).to_string())
for d in ('Bedaquiline','Clofazimine'):
    a=RW[(RW.drug==d)].set_index('group'); q=a.loc['repeat, pump intact']; z=a.loc['no variant, pump intact']; print(d,stats.fisher_exact([[q.R,q.n-q.R],[z.R,z.n-z.R]]), stats.fisher_exact([[q.R,q.n-q.R],[a.loc['other frameshift, pump intact'].R,a.loc['other frameshift, pump intact'].n-a.loc['other frameshift, pump intact'].R]])[1])
# share of frameshift origins that fall in repeats, by gene, CRyPTIC
GEN=dict(gname,glpK='Rv3696c',mmpL5='Rv0676c'); out=[]
for a,tag in GEN.items():
    s,e,_=rng(tag); r=indels(tag); r=r[((r.ref.str.len()-r.alt.str.len())%3!=0)]
    Lh=LR[(LR.k==1)&(LR.n>=6)&(LR.s<e)&(LR.e>=s)]; bp=int((Lh.e-Lh.s).sum()); hot=0; oth=0
    for (p_,rf,al),q in r.groupby(['p','ref','alt']):
        c=len(set(orig(set(q.i))[0])); sc=q.sc.iloc[0]
        if sc and sc[1]==1 and sc[3]>=6: hot+=c
        else: oth+=c
    L0=e-s+1; pval=stats.binomtest(hot,hot+oth,bp/L0,alternative='greater').pvalue if bp and hot+oth else np.nan; out.append((a,L0,bp,hot,oth,100*hot/max(hot+oth,1),100*bp/L0,pval))
HT=pd.DataFrame(out,columns='gene length tract_bp origins_in_tract origins_elsewhere pct_events pct_length p'.split()); print(HT.round(4).to_string()); print(HT[['origins_in_tract','origins_elsewhere','tract_bp','length']].sum())
r=G[G.tag=='Rv0678'].iloc[0]; cds=REF[r.s-1:r.e]; tl=lambda q:''.join(CODE[q[i:i+3]] for i in range(0,len(q)-2,3)); ti=cds.index('GGGGGG'); print(ti,tl(cds)); print('7',tl(cds[:ti]+'G'+cds[ti:]).split('*')[0]); print('5',tl(cds[:ti]+cds[ti+1:]).split('*')[0])

# ---- Refine the independent set and fetch the solved structure
RW=[]
for d in ('Bedaquiline','Clofazimine'):
    P=PH[d]; cr=set(P[P.box.astype(str).str.contains('CRyPTIC')].sample_id); Q=P[~P.sample_id.isin(cr)&(P.phenotypic_category!='CC-ATU')].copy(); Q['o']=Q.phenotypic_category.map({'WHO':0,'CC':1,'ALL':2}); Q=Q.sort_values('o').drop_duplicates('sample_id'); y=Q.set_index('sample_id').phenotype=='R'; print(d,len(y),Q.box.value_counts().to_dict())
    for lab,S in (('no variant, pump intact',set(y.index)-anyw-pw),('no variant, pump lost',(set(y.index)-anyw)&pw),('repeat, pump intact',tr_-pw),('repeat, pump lost',tr_&pw),('repeat, mixed',trlow-pw),('other frameshift, pump intact',of-pw),('other frameshift, pump lost',of&pw)):
        s_=[i for i in S if i in y.index]; k=int(y.loc[s_].sum()); nn=len(s_); lo,hi=stats.binomtest(k,nn).proportion_ci(method='wilson') if nn else (np.nan,)*2; RW.append((d,lab,nn,k,k/nn if nn else np.nan,lo,hi))
RW=pd.DataFrame(RW,columns='drug group n R share low high'.split()); print(RW.round(3).to_string())
for d in ('Bedaquiline','Clofazimine'):
    a=RW[(RW.drug==d)].set_index('group'); q=a.loc['repeat, pump intact']; z=a.loc['no variant, pump intact']; print(d,stats.fisher_exact([[q.R,q.n-q.R],[z.R,z.n-z.R]])[1])
print(subprocess.run(f"find {W0}/.cache -iname '*af*' -maxdepth 4 | head; find {W0}/.cache -name '*4nb5*'",shell=True,capture_output=True,text=True).stdout)
for u in ('https://www.ebi.ac.uk/pdbe/entry-files/download/pdb4nb5.ent','https://files.rcsb.org/download/4NB5.pdb'):
    try: b=get(u,AM+'/4nb5.pdb',k=1); print(u,len(b)); break
    except Exception as e: print(u,repr(e)[:150])

# ---- Prepare the values for the figure
print([ (r.gene,r.origins_in_tract,r.origins_elsewhere,r.p) for r in HT.itertuples() if r.origins_in_tract])
grp=collections.OrderedDict([('No change',(set(WTs)-PUMP)),('7 copies',EXP-PUMP),('5 copies',CON-PUMP),('Other frameshift',OTH-PUMP),('7 copies, pump lost',EXP&PUMP),('Pump lost only',set(WTs)&PUMP)])
lev=[.015,.03,.06,.12,.25,.5,1,2,4]; b_=T.BDQ_MIC; yv=Y.BDQ.values; DT=[]
for k,S in grp.items():
    v=yv[sorted(S)]; v=v[~np.isnan(v)]; c=[int((np.round(2**v,3)==q).sum()) for q in lev]; print(k,len(v),c,sum(c),round(2**np.median(v),3)); DT+=[(k,len(v),q,m) for q,m in zip(lev,c)]
DT=pd.DataFrame(DT,columns='group isolates mic count'.split())
ca={}
for l in open(AM+'/4nb5.pdb'):
    if l[:6]=='ENDMDL': break
    if l[:4]=='ATOM' and l[12:16].strip()=='CA' and l[16] in ' A': ca.setdefault(l[21],[]).append((int(l[22:26]),l[17:20],float(l[30:38]),float(l[38:46]),float(l[46:54])))
print({k:(len(v),v[0][0],v[-1][0]) for k,v in ca.items()}); three=dict(ALA='A',ARG='R',ASN='N',ASP='D',CYS='C',GLN='Q',GLU='E',GLY='G',HIS='H',ILE='I',LEU='L',LYS='K',MET='M',PHE='F',PRO='P',SER='S',THR='T',TRP='W',TYR='Y',VAL='V',MSE='M'); pt=tl(cds)
print({k:np.mean([three.get(a,'?')==pt[i-1] for i,a,*_ in v if 0<i<=len(pt)]) for k,v in ca.items()}); print([l.strip() for l in open(AM+'/4nb5.pdb') if l[:5]=='TITLE' or 'BIOMOLECULE' in l or 'RESOLUTION.' in l][:8]); 
# contacts to choose the dimer
ks=list(ca); 
for i in range(len(ks)):
    for j in range(i): a=np.array([v[2:] for v in ca[ks[i]]]);b=np.array([v[2:] for v in ca[ks[j]]]); print(ks[j],ks[i],int((np.linalg.norm(a[:,None]-b[None],axis=2)<8).sum()))
seqs={}; 
p7=tl(cds[:ti]+'G'+cds[ti:]); p5=tl(cds[:ti]+cds[ti+1:]); print(len(p7.split('*')[0]) if '*' in p7 else 'no stop',len(p5.split('*')[0]))
ext=REF[r.s-1:r.e+300] if False else None
r0=G[G.tag=='Rv0678'].iloc[0]; print(len(pt)-1, cds[ti-6:ti+15])
pickle.dump(dict(RS=RS,DT=DT,LM=LM,RW=RW,HT=HT,PR=PR,ca=ca,thr=thr,CO=CO),open(AM+'/figdata.pkl','wb'))

# ---- Revise the figure and draft the supplementary one
s=code
s=s.replace("b.text(.99,.02,'lost or altered\\nafter a shift',transform=b.transAxes,color='#A84E0B',fontsize=6,ha='right',va='bottom'); b.text(.99,.98,'unchanged',transform=b.transAxes,color='#3F6A94',fontsize=6,ha='right',va='top')",
"for k,(q,t_) in enumerate((('#9DB8D2','unchanged'),('#111111','encoded by the repeat'),(OR,'altered or lost'))): fig.text(105.5/WW+.012,1-(38.5+k*3.4)/HH,t_,fontsize=6,va='center'); fig.patches.append(mpl.patches.Rectangle((105/WW,1-(39.3+k*3.4)/HH),1.8/WW,1.6/HH,transform=fig.transFigure,fc=q,ec='none'))")
s=s.replace("b=ax_(104,4,74,43)","b=ax_(112,4,66,41)").replace("nf.letter(b,'b',dx=2,dy=-6)","nf.letter(b,'b',dx=-14,dy=-6)")
s=s.replace("'Rv0678, bedaquiline'","'$\\\\it{Rv0678}$, bedaquiline'").replace("'glpK, ethambutol'","'$\\\\it{glpK}$, ethambutol'").replace("-.17","-.2").replace("'s',.17","'s',.2")
s=s.replace("d.axvline(4.5,color=GR,lw=.6,ls=(0,(4,3)))","d.axvline(4.5,color=GR,lw=.6,ls=(0,(4,3))); d.text(4.7,-.75,'resistant',fontsize=6,color='#555555',va='center')")
open(N+'/src/fig9_resistance.py','w').write(s); code9=s
# matched pairs per origin, and data of the supplementary figure
MP=[]
for nm,S in (('7 copies',EXP-PUMP),('5 copies',CON-PUMP),('Other frameshift',OTH-PUMP)):
    ga,sa=orig(S); P=pairs(S,set(WTs)-PUMP,'BDQ'); P['g']=P.i.map(dict(zip(sa,ga))); q=P.groupby('g').agg(own=('y','mean'),rel=('yc','mean'),n=('i','size'),snps=('dist','median')).reset_index(); q['group']=nm; MP.append(q)
MP=pd.concat(MP,ignore_index=True); r_=MP[MP.group!='Other frameshift']; dd=(r_.own-r_.rel).values; print(len(dd),2**dd.mean(),(dd>0).sum(),stats.wilcoxon(dd).pvalue,stats.binomtest((dd>0).sum(),len(dd)).pvalue,2**np.percentile([rng_.choice(dd,len(dd)).mean() for _ in range(5000)],[2.5,97.5]))
FD=pickle.load(open(AM+'/figdata.pkl','rb')); FD['MP']=MP; FD['HT']=HT; pickle.dump(FD,open(AM+'/figdata.pkl','wb'))
sup=r'''
# supplementary figure: repeats and drug concentrations in M. tuberculosis (reads figdata.pkl made by analysis/31)
import pickle,numpy as np,pandas as pd,sys
sys.path.insert(0,SRC); import natfig as nf; nf.style(); plt=nf.plt; mpl=nf.mpl
F=pickle.load(open(DATA,'rb')); MM=nf.MM; WW,HH=180,122; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH])
a=ax_(16,10,38,38); nf.letter(a,'a',dx=-26); R=F['RS']; R=R[R.change=='any']; p=np.sort(np.clip(R.p.values,1e-300,1)); e=-np.log10((np.arange(len(p))+.5)/len(p)); a.plot([0,4.2],[0,4.2],color=GR,lw=.6,ls=(0,(4,3))); a.scatter(e,-np.log10(p),s=4,color=FIN,lw=0); a.set_xlabel('Expected −log$_{10}$ p'); a.set_ylabel('Observed −log$_{10}$ p'); a.set_xlim(0,4.3); a.set_ylim(0,14)
b=ax_(76,10,42,38); nf.letter(b,'b',dx=-28); M=F['MP']; x0=0; tk=[]
for k,(gq,col) in enumerate((('7 copies',OR),('5 copies',OR),('Other frameshift',FIN))):
    q=M[M.group==gq]
    for r in q.itertuples(): b.plot([k-.22,k+.22],[2**r.rel,2**r.own],color=col,lw=.5,alpha=.65 if gq!='Other frameshift' else .35); b.plot([k-.22],[2**r.rel],'o',ms=2.4,mfc='white',mec=col,mew=.6); b.plot([k+.22],[2**r.own],'o',ms=2.4,color=col,mew=0)
    tk.append(f'{gq}\n({len(q)})')
nf.logt(b,'y',[.015,.03,.06,.12,.25,.5,1]); b.set_xticks(range(3)); b.set_xticklabels(tk); b.set_ylabel('Bedaquiline MIC (mg l$^{-1}$)'); b.plot([],[],'o',ms=2.4,mfc='white',mec='#444444',mew=.6,label='closest relatives'); b.plot([],[],'o',ms=2.4,color='#444444',mew=0,label='with the change'); b.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2)
c=ax_(140,10,36,38); nf.letter(c,'c',dx=-26); H=F['HT']; H=H[H.origins_in_tract>0].set_index('gene').loc[['glpK','Rv0678','pepQ','mmpL5']]
c.plot(1000*H.origins_in_tract/H.tract_bp,range(4),'o',ms=4,color=OR,label='in the tract'); c.plot(1000*H.origins_elsewhere/(H.length-H.tract_bp),range(4),'o',ms=4,mfc='white',mec=FIN,label='rest of the gene')
for i,g in enumerate(H.index): c.plot([1000*H.origins_elsewhere[g]/(H.length[g]-H.tract_bp[g]),1000*H.origins_in_tract[g]/H.tract_bp[g]],[i,i],color='#CFCFCF',lw=.8,zorder=0)
nf.logt(c,'x',[1,10,100,1000,10000],['1','10','100','1,000','10,000']); c.set_xlim(.8,40000); c.set_yticks(range(4)); c.set_yticklabels(['$\\it{%s}$'%g for g in H.index]); c.set_ylim(3.5,-.5); c.set_xlabel('Frameshift origins per kb'); c.legend(loc='lower center',bbox_to_anchor=(.45,1.0),ncol=2,columnspacing=.8)
d=ax_(34,70,92,44); nf.letter(d,'d',dx=-54); L=F['LM']; full=dict(AMI='Amikacin',BDQ='Bedaquiline',CFZ='Clofazimine',DLM='Delamanid',EMB='Ethambutol',ETH='Ethionamide',INH='Isoniazid',KAN='Kanamycin',LEV='Levofloxacin',LZD='Linezolid',MXF='Moxifloxacin',RIF='Rifampicin',RFB='Rifabutin'); ds=sorted(full,key=lambda k:full[k])
for gq,col,mk,off,lab in (('glpK repeat, frame shifted',OR,'o',-.25,'repeat, frame shifted'),('glpK repeat, frame kept',ISO,'s',0,'repeat, frame kept'),('glpK other loss of function',FIN,'^',.25,'other loss of function')):
    t=L[L.group==gq].set_index('drug').loc[ds]; nf.forest(d,t.fold,t.low,t.high,np.arange(len(ds))+off,col,m=mk,fill=(t.p<.05/39).values,ms=2.8,lw=.7); d.plot([],[],mk,color=col,ms=2.8,label=f'{lab} ({int(t.isolates.iloc[0])})')
d.axvline(1,color=GR,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(d,'x',[.5,1,2,4]); d.set_xlim(.45,6); d.set_yticks(range(len(ds))); d.set_yticklabels([full[k] for k in ds]); d.set_ylim(len(ds)-.4,-.6); d.set_xlabel('MIC relative to isolates without a change in $\\it{glpK}$'); d.legend(loc='center left',bbox_to_anchor=(1.01,.5))
'''
open(N+'/src/sfig_resistance.py','w').write(sup)
for f_,q in (('f9',code9),('s20',sup)): fig,ns_=drawfig(q); fig.savefig(W0+f'/.cache/draft/{f_}.png',dpi=200); plt.close('all')

# ---- Write source data, the new supplementary table and the letters
from openpyxl.styles import Font
FG=OUT+'/figures/'; sd=OUT+'/supplementary_data/'
exec(re.search(r'def write\(path.*?(?=\nT=)',open(STR_WORK+'/str-prokaryotes/analysis/27_final_figures_and_tables.py').read(),re.S)[0])
def loadb(p):
    X=pd.read_excel(p,sheet_name=None,keep_default_na=False,na_values=['']); c=X['Contents']; return [(a,X[a],b) for a,b in zip(c.iloc[:,0],c.iloc[:,1]) if a in X and a!='Contents']
Q_=loadb(SDX); assert len(Q_)==98; shutil.copy(SDX,W0+'/.cache/Source_Data_prev3.xlsx')
fr=lambda d:d.rename(columns={'b':'effect_log2','k':'unit_length','units':'copies_commonest','n':'isolates_with_change'})
sc_=fr(RS.drop(columns=[c for c in ('fold',) if c in RS])); sc_['fold']=2**sc_.effect_log2
anys=sc_[sc_.change=='any'][['pos','gene','unit','copies_commonest','isolates_with_change','drug','fold','p']]
lm9=LM[LM.group.isin(['Rv0678 repeat, pump intact','Rv0678 other frameshift, pump intact'])]; lm20=LM[LM.group.str.startswith('glpK')]
rw=RW.rename(columns={'n':'isolates','R':'resistant'}); mp=MP.assign(mic_with_change=2**MP.own,mic_relatives=2**MP.rel).drop(columns=['own','rel','g']).rename(columns={'n':'isolates','snps':'median_snp_distance'})
new9=[('Fig9c',anys,'Length changes at 610 repeats against the MIC of 13 drugs in M. tuberculosis (also Supplementary Fig. 20a)'),('Fig9d',DT.rename(columns={'group':'state','mic':'bedaquiline_MIC_mg_per_l'}),'Isolates by state of the Rv0678 tract and bedaquiline MIC'),('Fig9e',lm9,'Effect of frameshifts in Rv0678 on the MIC of 13 drugs'),('Fig9f',rw,'Resistant isolates in the WHO catalogue data without a CRyPTIC measurement')]
new20=[('SFig20b',mp,'Bedaquiline MIC per independent origin and in close relatives'),('SFig20c',HT,'Independent frameshifts inside homopolymers of at least six bases and elsewhere in the gene'),('SFig20d',lm20,'Effect of changes in glpK on the MIC of 13 drugs')]
j=[k for k,z in enumerate(Q_) if z[0].startswith('Fig8')][-1]+1; write(SDX,'Source Data. One sheet per figure panel; species values for Fig. 2a are in Supplementary Data 3.',Q_[:j]+new9+Q_[j:]+new20); print(len(Q_)+7)
mics=[c for c in T if c.endswith('_MIC')]; st_=pd.Series('6 copies, no other change in Rv0678',index=range(n)); 
def iso(S,ga=None): return T.iloc[sorted(S)][['ENA_SAMPLE','UNIQUEID']+mics].copy()
A1=iso(EXP|CON|OTH); ix=sorted(EXP|CON|OTH); A1.insert(2,'tract',['7 copies' if i in EXP else '5 copies' if i in CON else '6 copies, frameshift elsewhere' for i in ix]); A1.insert(3,'pump',['lost' if i in PUMP else 'intact' for i in ix])
om={}
for nm,S in (('L',EXP),('S',CON),('F',OTH)): ga,sa=orig(S); u=list(dict.fromkeys(ga)); om.update({i:f'{nm}{u.index(g)+1}' for i,g in zip(sa,ga)})
A1.insert(4,'origin',[om[i] for i in ix]); A2=iso(GLP); A2.insert(2,'copies_of_C',[7+int(gv[i]) for i in sorted(GLP)])
hits=sc_[(sc_.p<thr)].copy(); oc={}
for r in hits.drop_duplicates(['pos','unit_length','change']).itertuples(): S,_v=cset(r.pos,r.unit_length,r.change); oc[(r.pos,r.unit_length,r.change)]=len(set(orig(S)[0]))
hits['origins']=[oc[(r.pos,r.unit_length,r.change)] for r in hits.itertuples()]; print(hits.sort_values('p')[['pos','gene','change','drug','fold','p','origins']].to_string())
p15=sd+'Supplementary_Data_15_drug_resistance.xlsx'
write(p15,'Supplementary Data 15. Repeat length and drug resistance in M. tuberculosis',[('Repeat_scan',sc_,'Length changes at 610 repeats (any, longer, shorter) against log2 MIC of 13 drugs; positions refer to NC_000962.3'),('Top_repeats',hits.sort_values('p'),'Tests that pass p = 3e-6, with the number of independent origins'),('Group_effects',LM,'Effects of changes in Rv0678 and glpK by group on the MIC of 13 drugs'),('Close_relatives',mp,'Bedaquiline MIC per independent origin and in the five closest relatives'),('Rv0678_isolates',A1,'Isolates with a frameshift in Rv0678: tract, pump, origin and MICs'),('glpK_isolates',A2,'Isolates with a changed seven-cytosine tract in glpK, and MICs'),('Frameshift_origins',HT,'Independent frameshifts in homopolymers of at least six bases and elsewhere, by gene'),('WHO_catalogue_data',rw,'Resistant isolates by group in the WHO catalogue data without a CRyPTIC measurement')]); print(os.path.getsize(p15)/1e6)
s=open(MS+'/sidata.md').read().rstrip()+'\n**Supplementary Data 15.** Repeat length and drug resistance in *M. tuberculosis*: tests of 610 repeats against 13 drugs, isolates with changes in *Rv0678* and *glpK*, comparison with close relatives, and the separate set of isolates.'; open(MS+'/sidata.md','w').write(s)
m=open(MS+'/methods_new.py').read(); open(MS+'/methods_new.py','w').write(rp(m,'*N. gonorrhoeae* FA','*Neisseria gonorrhoeae* FA'))
c=open(MS+'/cover.md').read(); c=rp(c,'Five findings','Six findings'); c=rp(c,'\n\nThe work should be useful','\n- In *Mycobacterium tuberculosis*, gain or loss of a single guanine in a six-base repeat raises the inhibitory concentration of bedaquiline, a core drug for resistant tuberculosis, 3.8-fold. This was the strongest of 610 repeats tested against 13 drugs in 12,287 isolates, and it held in separate isolates from the WHO catalogue.\n\nThe work should be useful'); open(MS+'/cover.md','w').write(c)
k=open(MS+'/check.md').read(); k=rp(k,'- Roles of the candidate genes','- Frameshifts at the *Rv0678* tract are a known cause of bedaquiline resistance. New here are the scan of all repeats, the equal effect of gain and loss, and the MICs of the clone without a pump; check this against the current literature. The case rests on 18 isolates with an intact pump (12 origins) in the main set. We made no mutants ourselves; the causal evidence comes from published selection experiments.\n- The WHO isolates were compared without allowance for relatedness, and resistant isolates are probably over-represented among them.\n- The clone without a pump is a single lineage. The scan has an excess of small p-values, so repeats near the threshold are candidates only.\n- Roles of the candidate genes'); k=rp(k,'| 8 (8 figures) |','| 9 (9 figures) |'); open(MS+'/check.md','w').write(k)
