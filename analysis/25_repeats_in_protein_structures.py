# Repeats on predicted protein structures, and arrays inside genes (Fig. 5f,g, Supplementary Fig. 10c,e); needs src/afdb.py, afrep.py, ribbon.py and ingene.py
# These are the analysis cells in the order they were run. Paths start at the work folder named in CS_WORKDIR.

# ---- Start downloading predicted structures of 15 prokaryotic proteomes
AF=N+'/af'; os.makedirs(AF,exist_ok=True)
open(N+'/src/afdb.py','w').write(r'''# streams AlphaFold proteome archives and keeps, per protein, sequence, pLDDT, CA coordinates and a burial count
import sys,os,tarfile,gzip,io,pickle,time,urllib.request,numpy as np
from multiprocessing import Pool
OUT=sys.argv[1]; L=sys.argv[2:]; A3=dict(ALA='A',ARG='R',ASN='N',ASP='D',CYS='C',GLN='Q',GLU='E',GLY='G',HIS='H',ILE='I',LEU='L',LYS='K',MET='M',PHE='F',PRO='P',SER='S',THR='T',TRP='W',TYR='Y',VAL='V')
def parse(t):
    q=[];b=[];ca=[];cb=[]; last=None
    for l in t.split('\n'):
        if l.startswith('ATOM'):
            w=l.split(); at=w[3]
            if at=='CA': q.append(A3.get(w[5],'X')); b.append(float(w[14])); ca.append((float(w[10]),float(w[11]),float(w[12]))); cb.append(ca[-1])
            elif at=='CB': cb[-1]=(float(w[10]),float(w[11]),float(w[12]))
    ca=np.array(ca,np.float32); cb=np.array(cb,np.float32); n=np.zeros(len(q),np.int16)
    for i in range(0,len(q),500): n[i:i+500]=(((cb[i:i+500,None]-cb[None])**2).sum(-1)<100).sum(1)-1
    return ''.join(q),np.round(b).astype(np.uint8),ca.astype(np.float32),n
class Rd(io.RawIOBase):
    def __init__(s,u): s.u=u; s.p=0; s.r=None; s.n=None
    def readable(s): return True
    def readinto(s,b):
        for k in range(12):
            try:
                if s.r is None:
                    s.r=urllib.request.urlopen(urllib.request.Request(s.u,headers={'Range':'bytes=%d-'%s.p}),timeout=90); s.n=s.p+int(s.r.headers['Content-Length'])
                d=s.r.read(len(b))
                if not d and s.p<s.n: raise IOError('short')
                b[:len(d)]=d; s.p+=len(d); return len(d)
            except Exception as e: s.r=None; time.sleep(2+3*k)
        raise IOError('gave up')
def go(f):
    o=f'{OUT}/{f}.pkl'
    if os.path.exists(o): return
    D={}; t0=time.time()
    with tarfile.open(fileobj=io.BufferedReader(Rd('https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/'+f+'.tar'),1<<20),mode='r|') as T:
        for m in T:
            if m.name.endswith('.cif.gz') and 'model' in m.name: D[os.path.basename(m.name).split('-model')[0]]=parse(gzip.decompress(T.extractfile(m).read()).decode())
    pickle.dump(D,open(o+'.t','wb'),4); os.replace(o+'.t',o); print(f,len(D),round(time.time()-t0),flush=True)
with Pool(2) as p: p.map(go,L,chunksize=1)
print('DONE',flush=True)
''')
AFL='''UP000000429_85962_HELPY_v6 UP000000535_242231_NEIG1_v6 UP000000579_71421_HAEIN_v6 UP000000799_192222_CAMJE_v6 UP000000625_83333_ECOLI_v6 UP000002438_208964_PSEAE_v6 UP000001584_83332_MYCTU_v6 UP000000805_243232_METJA_v6 UP000000806_272631_MYCLE_v6 UP000000586_171101_STRR6_v6 UP000008816_93061_STAA8_v6 UP000001014_99287_SALTY_v6 UP000002716_300267_SHIDS_v6 UP000007841_1125630_KLEPH_v6 UP000006304_1133849_9NOCA1_v6'''.split()
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/afdb.py',AF]+AFL,stdout=open(AF+'/log','w'),stderr=subprocess.STDOUT)
import time; time.sleep(45); print(open(AF+'/log').read(), sh(f'ls -la {AF}; ps aux | grep afdb | head -5'))

# ---- Fetch the genomes that match the predicted proteomes
GCF=dict(HELPY='GCF_000008525.1',NEIG1='GCF_000006845.1',HAEIN='GCF_000027305.1',CAMJE='GCF_000009085.1',ECOLI='GCF_000005845.2',PSEAE='GCF_000006765.1',MYCTU='GCF_000195955.2',METJA='GCF_000091665.1',MYCLE='GCF_000195855.1',STRR6='GCF_000007045.1',STAA8='GCF_000013425.1',SALTY='GCF_000006945.2',SHIDS='GCF_000012005.1',KLEPH='GCF_000240185.1',**{'9NOCA1':'GCF_000250675.2'})
os.makedirs(AF+'/g',exist_ok=True)
def ggen(x):
    k,a=x; f=f'{AF}/g/{k}.fna'
    if os.path.exists(f): return k,'ok'
    n=a[4:13]; base=f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{n[:3]}/{n[3:6]}/{n[6:9]}/'
    try:
        d=re.findall(r'href="('+re.escape(a)+r'[^"/]*)/',dl(base).decode()); b=gzip.decompress(dl(f'{base}{d[0]}/{d[0]}_genomic.fna.gz')); open(f,'wb').write(b); return k,b[:90],len(b)
    except Exception as e: return k,repr(e)[:80]
with ThreadPoolExecutor(3) as ex: [print(x) for x in ex.map(ggen,GCF.items())]
print(open(AF+'/log').read(),open(HB+'/reads.log').read()[-1500:])

# ---- Download the structure archives in parallel pieces
s=open(N+'/src/afdb.py').read()
i=s.index('class Rd'); j=s.index('def go(f)')
s=s[:i]+r'''def fetch(f):
    from concurrent.futures import ThreadPoolExecutor
    u='https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/'+f+'.tar'; p=f'{OUT}/{f}.tar'; n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length']); C=8<<20
    with open(p,'wb') as h: h.truncate(n)
    def part(o):
        for k in range(40):
            try:
                d=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':f'bytes={o}-{min(n,o+C)-1}'}),timeout=60).read()
                if len(d)!=min(n,o+C)-o: raise IOError('short')
                fd=os.open(p,os.O_WRONLY); os.pwrite(fd,d,o); os.close(fd); return
            except Exception as e: time.sleep(1+min(k,8))
        raise IOError('gave up')
    with ThreadPoolExecutor(14) as ex: list(ex.map(part,range(0,n,C)))
    return p
'''+s[j:]
s=s.replace("with tarfile.open(fileobj=io.BufferedReader(Rd('https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/'+f+'.tar'),1<<20),mode='r|') as T:","p=fetch(f)\n    with tarfile.open(p) as T:")
s=s.replace("os.replace(o+'.t',o);","os.replace(o+'.t',o); os.remove(p);").replace('with Pool(2) as p: p.map(go,L,chunksize=1)','with Pool(2) as p: p.map(go,L,chunksize=1)')
open(N+'/src/afdb.py','w').write(s); sh('pkill -f src/afdb.py'); time.sleep(1)
AFL=[x for x in '''UP000000799_192222_CAMJE_v6 UP000001584_83332_MYCTU_v6 UP000002438_208964_PSEAE_v6 UP000000625_83333_ECOLI_v6 UP000000805_243232_METJA_v6 UP000008816_93061_STAA8_v6 UP000000586_171101_STRR6_v6 UP000000806_272631_MYCLE_v6'''.split()]
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/afdb.py',AF]+AFL,stdout=open(AF+'/log2','w'),stderr=subprocess.STDOUT)
time.sleep(8); a=sh('cat /proc/net/dev | grep eth0'); time.sleep(10); b=sh('cat /proc/net/dev | grep eth0'); print((int(b.split()[1])-int(a.split()[1]))/1e7,'MB/s',open(AF+'/log2').read())

# ---- Fetch the remaining proteomes and map repeats in the finished ones
s=open(N+'/src/afdb.py').read()
s=s.replace("n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length']); C=8<<20","n=0; C=8<<20\n    for k in range(30):\n        try: n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length']); break\n        except Exception: time.sleep(2+k)")
s=s.replace("def go(f):","def go(f):\n    try: go_(f)\n    except Exception as e: print('ERR',f,repr(e)[:200],flush=True)\ndef go_(f):")
open(N+'/src/afdb.py','w').write(s)
AFL='UP000000799_192222_CAMJE_v6 UP000002438_208964_PSEAE_v6 UP000001584_83332_MYCTU_v6 UP000000625_83333_ECOLI_v6 UP000007841_1125630_KLEPH_v6 UP000006304_1133849_9NOCA1_v6'.split()
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/afdb.py',AF]+AFL,stdout=open(AF+'/log2','a'),stderr=subprocess.STDOUT)
for k in ('STAA8','METJA','MYCLE','STRR6'): doit(k)
for k in ('HELPY','NEIG1','HAEIN'): doit(k)
print(open(HB+'/reads.log').read()[-2500:]); print(sh(f'ls -la {HB}/r; ps aux | grep gutreads | grep -v grep | wc -l; free -g | head -2'))

# ---- Test whether repeats fall in flexible parts of predicted proteins
for k in ('ECOLI','KLEPH'): doit(k)
RA=pd.concat([RP[k][1] for k in RP]).reset_index(drop=True); print(len(RA),RA.sp.value_counts().to_dict())
RA['low']=RA.pl<70; RA['vlow']=RA.pl<50; RA['cp']=(RA.j-RA.i)//RA.k; RA['frac']=(RA.r0+RA.r1)/2/RA.len
def bs(d,f,B=1000,s=0):
    rg=np.random.default_rng(s); d=d.assign(pk=d.sp+d.acc); g=[x for _,x in d.groupby('pk')]; import itertools
    v=[f(d)]; tab=d.groupby('pk').agg(l=('low','sum'),n=('low','size'),e=('f70','sum')); A=tab.values.astype(float); r=[]
    for _ in range(B): a=A[rg.integers(0,len(A),len(A))].sum(0); r.append((a[0]/a[1],a[2]/a[1],a[0]/max(a[2],1e-9)))
    a=A.sum(0); lo,hi=np.percentile(r,[2.5,97.5],axis=0); return a[0]/a[1],lo[0],hi[0],a[2]/a[1],a[0]/a[2],lo[2],hi[2],len(d),len(tab)
rows=[]
for c in ('A/T tract','G/C tract','2 or 4 bp unit','5, 7 or 8 bp unit','3 bp unit','6 or 9 bp unit'):
    rows.append((c,'all')+bs(RA[RA.cls==c],lambda d:0)); d=RA[(RA.cls==c)&(RA.sp!='MYCTU')]; rows.append((c,'noTB')+bs(d,lambda d:0))
print(pd.DataFrame(rows,columns='cls set low lo hi expected ratio rlo rhi n prot'.split()).round(3).to_string())
for c in ('2 or 4 bp unit','3 bp unit','6 or 9 bp unit','5, 7 or 8 bp unit'):
    d=RA[RA.cls==c]; print(c,d.groupby(pd.cut(d.cp,[2,3,4,5,6,8,100])).agg(n=('low','size'),low=('low','mean'),exp=('f70','mean')).round(2).T.to_string())
print(open(HB+'/reads.log').read()[-2500:],open(AF+'/log2').read()[-300:],open(SCR+'/loci.log').read()[-200:])

# ---- Compare flexible and folded positions of repeats that vary between strains
CN=dict(HELPY='Helicobacter_pylori',NEIG1='Neisseria_gonorrhoeae',HAEIN='Haemophilus_influenzae',CAMJE='Campylobacter_jejuni',MYCTU='Mycobacterium_tuberculosis',PSEAE='Pseudomonas_aeruginosa',ECOLI='Escherichia_coli')
def dec(v): return ''.join('ACGT'[(int(v)>>(2*(11-j)))&3] for j in range(12))
GEN={k:afrep.reads(f'{AF}/g/{k}.fna') for k in RP}
RA['g0']=np.where(RA.st=='+',RA.lo-1+RA.i,RA.hi-RA.j); RA['L']=RA.j-RA.i
# '-' strand: hi is the first coding base (1-based) counted from the start codon
u=[];d_=[]
for x in RA.itertuples():
    s=GEN[x.sp][x.c]; 
    a=int(x.g0); seg=s[a:a+x.L]; u.append(s[max(0,a-12):a]); d_.append(s[a+x.L:a+x.L+12])
RA['u']=u;RA['d']=d_; chk=[(lambda s:(s[int(x.g0):int(x.g0)+x.L] if x.st=='+' else rc(s[int(x.g0):int(x.g0)+x.L])).startswith(x.unit))(GEN[x.sp][x.c]) for x in RA.itertuples()]; print('unit check',np.mean(chk))
RA['var']=np.nan; RA['alleles']=np.nan; RA['switch']=np.nan
for k,cn in CN.items():
    if k not in RP: continue
    L=pickle.load(open(f'{N}/case/an_{cn}.pk','rb'))['L']; D={}
    for r in L.itertuples():
        v=int(r.key); D[(r.k,dec(v>>28),dec((v>>4)&((1<<24)-1)))]=(r.alleles,r.switch,r.n)
    ix=RA.index[RA.sp==k]; n=0
    for i in ix:
        x=RA.loc[i]; h=D.get((x.k,x.u,x.d)) or D.get((x.k,rc(x.d),rc(x.u)))
        if h: n+=1; RA.loc[i,['alleles','switch']]=h[:2]; RA.loc[i,'var']=float(h[0]>1)
    print(k,len(ix),'matched',n,'variable',RA.loc[ix,'var'].sum())
v=RA[RA['var'].notna()]; print(v.groupby(['cls','var']).agg(n=('low','size'),low=('low','mean'),exp=('f70','mean'),end=('frac',lambda x:(np.minimum(x,1-x)<.1).mean())).round(2).to_string())
# amino-acid matched expectation: same first three residues elsewhere in the same proteome
KM={}
for k in RP:
    if k not in AFP: AFP[k]=pickle.load(open(glob.glob(f'{AF}/UP*_{k}_v6.pkl')[0],'rb'))
def kmer_low(k,mot,ex):
    n=l=0
    for nme,(q,pl,ca,nb) in AFP[k].items():
        if nme in ex or mot not in q: continue
        i=q.find(mot)
        while i>=0: n+=1; l+=pl[i:i+len(mot)].mean()<70; i=q.find(mot,i+1)
    return n,l
rows=[]; cache={}
for x in RA.itertuples():
    m_=len(x.aa); c0=max(0,m_//2-1); mot=x.aa[c0:c0+3]; key=(x.sp,mot)
    if key not in cache: cache[key]=kmer_low(x.sp,mot,set(RA.name[(RA.sp==x.sp)&RA.aa.str.contains(mot,regex=False)]))
    n,l=cache[key]; rows.append(l/n if n>=10 else np.nan)
RA['aa_exp']=rows; q=RA.dropna(subset=['aa_exp']); print(q.groupby('cls').agg(n=('low','size'),low=('low','mean'),protein=('f70','mean'),same_aa=('aa_exp','mean')).round(3)); RA.to_pickle(AF+'/RA.pkl')
print(open(HB+'/reads.log').read()[-2500:],open(AF+'/log2').read()[-120:],open(SCR+'/loci.log').read()[-100:])

# ---- Complete the structure analysis with twelve proteomes
sh('pkill -f src/afdb.py; rm -f '+AF+'/*.tar')
for k in ('ECOLI','KLEPH'): doit(k)
def build_RA():
    RA=pd.concat([RP[k][1] for k in RP]).reset_index(drop=True); RA['low']=RA.pl<70; RA['cp']=(RA.j-RA.i)//RA.k; RA['frac']=(RA.r0+RA.r1)/2/RA.len; RA['g0']=np.where(RA.st=='+',RA.lo-1+RA.i,RA.hi-RA.j); RA['L']=RA.j-RA.i; u=[];d_=[]
    for x in RA.itertuples():
        s=GEN[x.sp][x.c]; a=int(x.g0); u.append(s[max(0,a-12):a]); d_.append(s[a+x.L:a+x.L+12])
    RA['u']=u;RA['d']=d_; RA['var']=np.nan; RA['alleles']=np.nan; RA['switch']=np.nan
    for k,cn in CN.items():
        L=pickle.load(open(f'{N}/case/an_{cn}.pk','rb'))['L']; D={}
        for r in L.itertuples(): v=int(r.key); D[(r.k,dec(v>>28),dec((v>>4)&((1<<24)-1)))]=(r.alleles,r.switch,r.n)
        ix=RA.index[RA.sp==k]; n=0
        for i in ix:
            x=RA.loc[i]; h=D.get((x.k,x.u,x.d)) or D.get((x.k,rc(x.d),rc(x.u)))
            if h: n+=1; RA.loc[i,['alleles','switch']]=h[:2]; RA.loc[i,'var']=float(h[0]>1)
        print(k,len(ix),'matched',n,'variable',RA.loc[ix,'var'].sum())
    rows=[]; cache={}
    for x in RA.itertuples():
        m_=len(x.aa); c0=max(0,m_//2-1); mot=x.aa[c0:c0+3]; key=(x.sp,mot)
        if key not in cache: cache[key]=kmer_low(x.sp,mot,set(RA.name[(RA.sp==x.sp)&RA.aa.str.contains(mot,regex=False)]))
        n,l=cache[key]; rows.append(l/n if n>=10 else np.nan)
    RA['aa_exp']=rows; return RA
for k in RP:
    GEN[k]=GEN.get(k) or afrep.reads(f'{AF}/g/{k}.fna')
    if k not in AFP: AFP[k]=pickle.load(open(glob.glob(f'{AF}/UP*_{k}_v6.pkl')[0],'rb'))
RA=build_RA(); RA.to_pickle(AF+'/RA.pkl'); print(len(RA),RA.acc.nunique(),{k:len(AFP[k]) for k in AFP},sum(len(v) for v in AFP.values()))
RA['pk']=RA.sp+RA.acc
def bt(d,cols=('low','f70'),B=2000,s=0):
    rg=np.random.default_rng(s); t=d.groupby('pk')[list(cols)].agg('sum').join(d.groupby('pk').size().rename('n')); A=t.values.astype(float); a=A.sum(0); W=rg.multinomial(len(A),np.ones(len(A))/len(A),size=B)@A; o=W[:,0]/W[:,2]; e=W[:,1]/W[:,2]; r=o/e
    return dict(n=len(d),share=a[0]/a[2],lo=np.percentile(o,2.5),hi=np.percentile(o,97.5),exp=a[1]/a[2],ratio=a[0]/a[1],rlo=np.percentile(r,2.5),rhi=np.percentile(r,97.5))
CLN=['G/C tract','A/T tract','2 or 4 bp unit','5, 7 or 8 bp unit','3 bp unit','6 or 9 bp unit']
E1=pd.DataFrame([dict(cls=c,**bt(RA[RA.cls==c])) for c in CLN]); print(E1.round(3).to_string()); print('no TB'); print(pd.DataFrame([dict(cls=c,**bt(RA[(RA.cls==c)&(RA.sp!='MYCTU')])) for c in CLN]).round(3).to_string())
q=RA.dropna(subset=['aa_exp']); print('same amino acids'); print(pd.DataFrame([dict(cls=c,**bt(q[q.cls==c],('low','aa_exp'))) for c in CLN]).round(3).to_string())
v=RA[RA['var'].notna()].copy(); v['grp']=np.where(v.k%3==0,'in frame','frame-shifting'); E2=pd.DataFrame([dict(grp=g,var=z,**bt(v[(v.grp==g)&(v['var']==z)])) for g in ('in frame','frame-shifting') for z in (0,1)]); print(E2.round(3).to_string()); print(v.groupby(['grp','var']).sp.value_counts().unstack().fillna(0))
import scipy.stats as st_
for g in ('in frame','frame-shifting'):
    w=v[v.grp==g]; tb=pd.crosstab([w.sp],[w['var'],w.low]); 
    # Mantel-Haenszel odds ratio over species
    num=den=0
    for s_,x in w.groupby('sp'):
        a=((x['var']==1)&x.low).sum(); b=((x['var']==1)&~x.low).sum(); c=((x['var']==0)&x.low).sum(); dd=((x['var']==0)&~x.low).sum(); n=len(x); num+=a*dd/n; den+=b*c/n
    print(g,'MH OR',num/den)

# ---- List candidate proteins for the structure panels
pr_=c['product'].fillna(''); w=c[pr_.str.contains('restriction|methyl|adhes|pil|transferase|receptor|hemagg|PPE|PE|FtsY|Tol|autotrans|surface|membrane|flag|secre|effector|capsul|glyco',case=False)|(c.L>=30)]
print(w[['sp','acc','len','cls','unit','L','r0','r1','pl','plmean','var','alleles','switch','product']].round(2).to_string(max_colwidth=40,index=False))
print(open(HB+'/reads.log').read()[-1500:],open(SCR+'/loci.log').read()[-100:])

# ---- List uncharacterized genes that repeats switch, and prepare the in-gene array scan
open(N+'/src/ingene.py','w').write(open(N+'/src/hpscreen.py').read().replace("O=N+'/scr/hp'","O=N+'/scr/ing'").replace('''r=np.zeros(len(L),np.int16); lib.scan(ctypes.c_char_p(s.encode()),st.ctypes.data_as(V),en.ctypes.data_as(V),len(L),150,r.ctypes.data_as(V),ctypes.c_long(len(s)))''','''r=None''').replace('''            if any(0<=t<len(L) and st[t]<=p and en[t]>=q for t in (j,j-1)): continue
            for t,d in ((j,p-en[j] if j>=0 else 1e9),(j+1,st[j+1]-q if j+1<len(L) else 1e9)):
                if 0<=t<len(L) and d<=300: near[t]=1''','''            for t in (j,j-1):
                if 0<=t<len(L) and st[t]<=p and en[t]>=q:
                    c=L[t]; x=(p+q)/2; f=(x-st[t])/(en[t]-st[t]); out.append((c[4] or '',f'{a}|{sid}|{c[1]}',c[2]-c[1]+1,k,(q-p)//k,f if c[3]=='+' else 1-f,bool(c[7]))); break''').replace('''        same=np.zeros(len(L),bool)
        if len(L)>2: same[1:-1]=(sd[1:-1]==sd[:-2])&(sd[1:-1]==sd[2:])
        for i,c in enumerate(L):
            if 120<=c[2]-c[1]+1<=1500 and not c[7] and r[i]>=0: out.append((c[4] or '',f'{a}|{sid}|{c[1]}',c[2]-c[1]+1,int(r[i]),bool(same[i]),bool(near[i]),L[i-1][4] if i else '',L[i+1][4] if i+1<len(L) else ''))''','''        tot.update((c[4] or '') for c in L)''').replace("    out=[]\n    for sid","    out=[]; tot=collections.Counter()\n    for sid").replace("pickle.dump(out,","pickle.dump((out,dict(tot)),"))
sw=pd.read_excel(sd+'Supplementary_Data_11_case_studies.xlsx',sheet_name='Switched_genes'); h=sw[sw['product'].fillna('hypothetical protein').str.contains('hypothetical|DUF|uncharacter|domain-containing|UPF',case=False)]; print(len(sw),(sw['product'].fillna('hypothetical protein').str.startswith('hypothetical')).sum(),len(h)); print(h.sort_values('distinct_lengths',ascending=False).head(45)[['species','locus','unit','strains_with_locus','distinct_lengths','min','max','product','gene','difference_between_frames','share_intact']].round(2).to_string(index=False,max_colwidth=45)); print(sh(f'date; tail -1 {SCR}/hp.log; ls -la {SCR}|grep hc'))

# ---- Collect switched uncharacterized proteins and fetch the Pfam profiles
print(sh(f'mkdir -p {N}/pfam; cd {N}/pfam; curl -sS -m 30 https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/ | sed "s/<[^>]*>/ /g" | grep -i "hmm\\|relnotes" | head'))
subprocess.Popen(f'cd {N}/pfam && curl -sS --retry 10 -C - -O https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz && echo ok > done',shell=True)
CS=pd.read_pickle(N+'/case/CS.pkl'); SEQ=[]
swh=sw[sw['product'].fillna('hypothetical protein').str.contains('hypothetical|DUF|uncharacter|UPF',case=False)]
for sp_,d in swh.groupby('species'):
    a_=pickle.load(open(f"{N}/case/an_{sp_.replace(' ','_')}.pk",'rb')); U=a_['U']; asms=pickle.load(open(f"{N}/case/out_{sp_.replace(' ','_')}.pk",'rb'))['asms']; keys={int(k,16):k for k in d.locus}
    u=U[U.key.isin(keys)&U.ins&(U.ps==0)]; u=u.sort_values('val')
    for ky,q in u.groupby('key'):
        r=q.iloc[len(q)//2]; asm=asms[r.gi]; pid=None
        for l in gzip.open(f'{N}/case/{asm}.gff.gz','rt'):
            if '\tCDS\t' in l and l.startswith(r.acc+'\t'):
                w=l.split('\t')
                if int(w[3])-1<=r.st and int(w[4])>=r.st+r.ln: m_=re.search(r'protein_id=([^;\n]*)',w[8]); pid=m_.group(1) if m_ else None; s0,e0,st0=int(w[3]),int(w[4]),w[6]; break
        if not pid: continue
        sq=None
        for rec in gzip.open(f'{N}/case/{asm}.faa.gz','rt').read().split('>')[1:]:
            if rec.split(None,1)[0]==pid: sq=rec.split('\n',1)[1].replace('\n',''); break
        pos=(r.st-s0+1)/(e0-s0+1); pos=pos if st0=='+' else 1-pos-r.ln/(e0-s0+1); SEQ.append((sp_,keys[ky],asm,pid,r.val,round(pos,3),sq))
SEQ=pd.DataFrame(SEQ,columns='species locus asm protein units relpos seq'.split()); SEQ['len']=SEQ.seq.str.len(); print(len(swh),len(SEQ)); print(SEQ.drop(columns='seq').head(12)); SEQ.to_pickle(SCR+'/swhyp.pkl')

# ---- Find gene families that often carry arrays inside the gene
IG=[]; TOT=collections.Counter(); gb={}
for f in glob.glob(SCR+'/ing/*.pkl'):
    o_,t_=pickle.load(open(f,'rb')); a=os.path.basename(f)[:-4]; TOT.update(t_); gb[a]=(len(o_),sum(t_.values()))
    for p,i,bp,k,cp,fr,ps in o_: IG.append((p,a,bp,k,cp,fr,ps))
IG=pd.DataFrame(IG,columns='prod asm bp k cp frac ps'.split()); IG['order']=IG.asm.map(go_); IG['genus']=IG.asm.map(gt); print(len(IG),'in-gene arrays in',len(gb),'genomes; genes',sum(TOT.values()))
# expected: each genome's in-gene arrays spread over coding length is unknown here, so rank by share of copies that hold an array and number of orders
d=IG.drop_duplicates(['prod','asm','bp','frac']).groupby('prod').agg(arrays=('k','size'),genomes=('asm','nunique'),genera=('genus','nunique'),orders=('order','nunique'),k=('k',lambda x:x.mode().iloc[0]),shift=('k',lambda x:(x%3!=0).mean()),cp=('cp','median'),bp=('bp','median'),frac=('frac','median'),top_order=('order',lambda x:x.value_counts(normalize=True).iloc[0])); d['copies']=[TOT[p] for p in d.index]; d['per100']=100*d.arrays/d.copies
q=d[(d.genera>=8)&(d.orders>=4)].copy(); q['z']=q.per100; print(len(q)); print(q[q.per100>=2].sort_values('per100',ascending=False).head(40).round(2).to_string(max_colwidth=70)); base=len(IG)/sum(TOT.values()); print('base per 100 genes',100*base); IG.to_pickle(SCR+'/IG.pkl'); IGd=d

# ---- See which residues the in-gene arrays encode
for k in inp:
    if k.startswith('cl|') and k[3:] in list(nc.index)+['x'] or k[3:19] in ('GCF_004349355.1|','GCF_002846575.1|','GCF_035156415.1|','GCF_001747085.1|'):
        x=AN_.get(k); r=fa.loc['~'+k[3:]]; print(k[3:18],int(r.copies),int(r.genera),'near',int(r.near),round(nc.ratio.get(k[3:],0),1),'len',len(inp[k]),[(z[0],z[1]) for z in x[:2]] if x else inp[k][:40])
t=sq.sort_values('distinct_lengths',ascending=False).head(16)
for r in t.itertuples():
    k='sw|'+r.species.split()[0][0]+'. '+r.species.split()[1]+'|'+r.locus; x=AN_.get(k); s=r.seq; print(r.species[:14],r.unit,r.distinct_lengths,f'{r.min}-{r.max}',r.strains_with_locus,round(r.share_intact,2),r.product[:32],len(s),r.relpos,[(z[0],z[1],z[2][:45]) for z in x[:2]] if x else s[:200])
# residues encoded by in-gene arrays
want_=['CDF family Co(II)/Ni(II) efflux transporter DmeF','nickel/cobalt transporter','zinc ABC transporter substrate-binding protein','urease accessory protein UreE','hydrogenase nickel incorporation protein HypB','CobW family GTP-binding protein','metal ABC transporter solute-binding protein, Zn/Mn family','nickel pincer cofactor biosynthesis protein LarC','cobaltochelatase subunit CobN','FimV/HubP family polar landmark protein','signal recognition particle-docking protein FtsY','DNA polymerase III subunit gamma/tau','ribonuclease E','chaperonin GroEL','autotransporter outer membrane beta-barrel domain-containing protein','type I polyketide synthase','two-partner secretion domain-containing protein']
jobs_=collections.defaultdict(list)
for f in glob.glob(SCR+'/ing/*.pkl'):
    o_,_=pickle.load(open(f,'rb')); a=os.path.basename(f)[:-4]
    for p,i,bp,k,cp,fr,ps in o_:
        if p in want_: jobs_[a].append((p,i,bp,k,cp,fr))
print(len(jobs_)); RES=[]; t0=time.time()
def seqs(a):
    p=f'{N}/fna/{a}.fna.gz'; p=p if os.path.exists(p) else f'{N}/fna2/{a}.fna.gz'; return {r.split('\n',1)[0].split()[0]:r.split('\n',1)[1].replace('\n','').upper() for r in gzip.open(p,'rt').read().split('>')[1:]}
for a,L_ in jobs_.items():
    S_=seqs(a); g=f'{N}/gp/{a}.pk'; g=g if os.path.exists(g) else f'{N}/gpd/{a}.pk'; st={(c[0],c[1]):c[3] for c in pickle.load(open(g,'rb'))[1]}
    for p,i,bp,k,cp,fr in L_:
        _,sid,s0=i.split('|'); s0=int(s0); d_=S_[sid][s0-1:s0-1+bp]; d_=d_ if st[(sid,s0)]=='+' else rc(d_); aa=trn(d_); c=int(fr*bp/3); h=max(1,int(k*cp/6)); RES.append((p,a,k,cp,aa[max(0,c-h):c+h+1]))
RES=pd.DataFrame(RES,columns='prod asm k cp aa'.split()); RES['H']=RES.aa.map(lambda x:x.count('H')/max(1,len(x))); RES['HDE']=RES.aa.map(lambda x:sum(x.count(z) for z in 'HDE')/max(1,len(x))); RES.to_pickle(SCR+'/RES.pkl')
g=RES.groupby('prod').agg(n=('H','size'),H=('H','mean'),anyH=('H',lambda x:(x>=.25).mean()),DE=('aa',lambda x:np.mean([sum(z.count(q) for q in 'DE')/max(1,len(z)) for z in x])),PA=('aa',lambda x:np.mean([sum(z.count(q) for q in 'PA')/max(1,len(z)) for z in x])),ex=('aa',lambda x:x.iloc[0][:24])); print(g.round(2).to_string(max_colwidth=60),round(time.time()-t0))

# ---- Prepare the revised operon figure and test the metal-binding pattern
METAL=['CDF family Co(II)/Ni(II) efflux transporter DmeF','nickel/cobalt transporter','zinc ABC transporter substrate-binding protein','urease accessory protein UreE','hydrogenase nickel incorporation protein HypB','CobW family GTP-binding protein','metal ABC transporter solute-binding protein, Zn/Mn family','nickel pincer cofactor biosynthesis protein LarC']
ar_=IGd.loc[METAL]; Ntot=IGd.arrays.sum(); Ctot=sum(TOT.values()); mr=RES[RES['prod'].isin(METAL)]; print('metal arrays',ar_.arrays.sum(),'copies',ar_.copies.sum(),'fold',(ar_.arrays.sum()/Ntot)/(ar_.copies.sum()/Ctot),'his>=25%',(mr.H>=.25).mean(),len(mr),'genera',IG[IG['prod'].isin(METAL)].genus.nunique(),'orders',IG[IG['prod'].isin(METAL)]['order'].nunique(),'total arrays',Ntot)
q=IG[IG['prod'].isin(METAL)]; ord_=q.groupby('order').size(); rg=np.random.default_rng(0); og=IG.groupby('order').size(); A=pd.DataFrame(dict(m=ord_,t=og)).fillna(0).values; w=rg.multinomial(len(A),np.ones(len(A))/len(A),size=2000)@A; print('interval of fold',np.percentile((w[:,0]/w[:,1])/(ar_.copies.sum()/Ctot),[2.5,97.5]))
c4=open(REPO+'/figures/figure_5.py').read()
i=c4.index('# phyla'); j=c4.index('# between people'); k=c4.index('g=ax_(141,157,35,28)')
new_h=r'''# all families: insertion between neighbors against hairpin arms
q=ax_(139,113,37,32); PT=pd.read_pickle(N+'/scr/layout.pkl'); NM4={'four helix bundle protein':('TIGR02436',FAM,(-3,4),'right'),'GxxExxY protein':('GxxExxY',HUM,(-5,-1),'right'),'endonuclease domain-containing protein':('DUF559',ARM,(-5,1),'right'),'DUF559 domain-containing protein':(None,ARM,(0,0),'left')}
o_=PT[~PT.mobile&~PT.index.isin(NM4)]; mo=PT[PT.mobile]; q.scatter(100*o_.i_share_genus_mean,100*o_.hpg,s=2,color='#B9B9B9',lw=0,rasterized=True); q.scatter(100*mo.i_share_genus_mean,100*mo.hpg,s=7,marker='^',color='#7B5EA7',lw=0,zorder=3)
for f_,(l,cl,of,ha) in NM4.items():
    r=PT.loc[f_]; q.plot(100*r.i_share_genus_mean,100*r.hpg,'D',ms=3.6,color=cl,zorder=4)
    if l: q.annotate(l,(100*r.i_share_genus_mean,100*r.hpg),xytext=of,textcoords='offset points',ha=ha,va='center',fontsize=5.8)
q.plot([75,100,100],[20,20,20],lw=0); q.add_patch(Rectangle((75,20),26,54,fc='none',ec='#8F8F8F',lw=.5,ls=(0,(3,2)))); q.set_xlim(-3,103); q.set_ylim(-2,82); q.set_xticks([0,25,50,75,100]); q.set_yticks([0,20,40,60,80]); q.set_xlabel('Copies between genes that are\nneighbors in a relative (%)'); q.set_ylabel('Hairpin arms (%)'); q.scatter([],[],s=7,marker='^',color='#7B5EA7',lw=0,label='transposase, integrase'); q.scatter([],[],s=5,color='#B9B9B9',lw=0,label='other families'); q.legend(loc='lower center',bbox_to_anchor=(.42,1.0),ncol=2,columnspacing=.8,handletextpad=.1)
'''
new_i=r'''# between people
w=ax_(37,157,60,28); A4=pd.read_pickle(HB+'/arms_target.pkl'); O=pd.read_pickle(HB+'/O.pkl'); V=pd.read_pickle(HB+'/V.pkl'); pk=[('Odoribacter splanchnicus','O. splanchnicus'),('CAG-110 sp900540635','CAG-110 sp900540635'),('Prevotella sp900557255','Prevotella sp900557255'),('Bacteroides stercoris','B. stercoris'),('Akkermansia muciniphila_B','A. muciniphila B')]; A5=A4[(A4.side=='dn')&A4.full].copy(); A5['units']=(A5.ln//A5.unit.str.len()).astype(int)
for i,(s,l) in enumerate(pk):
    v=A5[A5.sp==s].units.value_counts().sort_index(); n=v.sum(); w.scatter(v.index,[i]*len(v),s=5+90*v/n,color=ARM,lw=0,zorder=3); w.text(14.6,i,f'n = {n}',va='center',fontsize=5.5)
w.set_yticks(range(5)); w.set_yticklabels([l for _,l in pk],style='italic'); w.set_ylim(4.6,-.6); w.set_xlim(1.2,17.4); w.set_xticks([2,4,6,8,10,12,14]); w.set_xlabel('Copies of the unit in the arm after the gene'); w.xaxis.grid(True,lw=.3,color='#E3E3E3'); w.set_axisbelow(True)
'''
c4n=c4[:i]+new_h+new_i+c4[k:]
c4n=c4n.replace("('g',58,107),('h',117,109)","('g',58,107),('h',119,107)").replace("phyla=pd.DataFrame([(l,v,hp.get(l)) for l,v in Ph],columns=['phylum','percent_finished','percent_human_gut']),","").replace("people=V.drop(columns=['irs']).rename(columns=dict(rep='species_genome',sp='species',pu='upstream_gene',pd='downstream_gene',g='genome',up='copies_before',dn='copies_after')),","people=A5[A5.sp.isin([s for s,_ in pk])][['sp','g','unit','units','ln']].rename(columns=dict(sp='species',g='genome',ln='arm_bp')),layout=PT.reset_index().rename(columns=dict(fam='family',i_share_genus_mean='share_inserted',hpg='share_with_arms')),")
open(N+'/src/fig4_operon.py','w').write(c4n); print(sh('which USalign; ls '+N+'/fhb/pdb | head'))

# ---- Extend Supplementary Data 8 and 10, and test flexibility within species

q['fr']=(q.unit.astype(str).str.len()%3==0)
def mhq(sp,v,low):
    a=b=0
    for s_ in np.unique(sp):
        k=sp==s_; n=k.sum(); A=(v&low&k).sum(); DD=(~v&~low&k).sum(); B=(v&~low&k).sum(); C=(~v&low&k).sum(); a+=A*DD/n; b+=B*C/n
    return a/b if b else np.nan
for f_ in (True,False):
    x=q[q.fr==f_].reset_index(drop=True); acc=x.acc.unique(); gi=[v for v in x.groupby('acc').groups.values()]; gi=[np.asarray(v) for v in gi]; sp_,v_,l_=x.sp.values.astype(str),x.v.values,x.low.values.astype(bool); bs=[]
    for _ in range(1000): I_=np.concatenate([gi[k] for k in rng.integers(0,len(gi),len(gi))]); bs.append(mhq(sp_[I_],v_[I_],l_[I_]))
    print(f_,len(x),int(v_.sum()),x[x.v].sp.value_counts().to_dict(),round(mhq(sp_,v_,l_),2),np.nanpercentile(bs,[2.5,97.5]).round(2))
    y=x[x.sp!='MYCTU']; print(' without M. tuberculosis',y.v.sum(),y[y.v].low.mean(),y[~y.v].low.mean())
G8=[]
def nice(d): return d
c8=X8['Contents']; T8=[(r.iloc[0],X8[r.iloc[0]],r.iloc[1]) for _,r in c8.iterrows() if r.iloc[0] in X8]
at=AT.merge(O[['rep','sp']].drop_duplicates('rep') if False else AT[[]],how='left',left_index=True,right_index=True) if False else AT.copy(); at=at[['rep','sp','g','side','unit','copies','ln','full','smp']].rename(columns={'rep':'species_genome','sp':'species','g':'genome','ln':'arm_bp','full':'whole_arm_in_contig','smp':'sample'})
T8=[(a,(at if a=='TIGR_between_samples' else b),(f'Copies of the unit in {len(at)} arms in genomes from different gut samples; Fig. 4i uses arms wholly within a contig, after the gene' if a=='TIGR_between_samples' else c)) for a,b,c in T8]
lo=LO_.drop(columns=['a','b']).rename(columns=dict(asm='genome',ph='phylum',kind='group',gu='gap_before_bp',gd='gap_after_bp',su='gene_before_same_strand',sd='gene_after_same_strand',sc='hairpin_score',n5='bases_before_gene',n3='bases_after_gene',pu='product_before',pd_='product_after',hp='hairpin',ar='array_beside')).drop(columns=['seq'],errors='ignore')
es=ES.rename(columns=dict(inserted='inserted_bp',pu='product_before',pd_='product_after',hp='hairpin')).drop(columns=['up','down'])
un=UI.loc[[i for i in UI.index if i.startswith(('~GCF_004349355.1|','~GCF_002846575.1|','~GCF_035156415.1|'))]].reset_index(); un.columns=['cluster','testable_copies','share_inserted','contexts']
nn=SRC_E['d']; ncx=nc.reset_index().rename(columns={'index':'cluster','fam':'cluster'}); ncx['domain']=[(AN_.get('cl|'+k) or [(None,None)])[0][1] for k in nc.index]
T8+=[('Layout_all_families',lay.rename(columns=dict(share='share_copies_with_arms',i_copies='testable_copies',i_genera='testable_genera',i_share='share_inserted_copies',i_contexts='contexts')),'All 11,259 named families: copies inserted between neighbors and copies with hairpin arms'),('Layout_six_families',SRC_E['a'],'Three signs in six families and control genes, with 95% intervals'),('Layout_copies',lo,'Copies read in one genome per genus, with hairpin score and arrays'),('Layout_empty_sites',es,'Copies aligned with the empty site of a relative'),('Layout_unnamed',un,'Three clusters of unnamed proteins with the same layout'),('Array_number_joint',SRC_E['b'],'Association of three families with array number, alone and jointly'),('Unnamed_beside_arrays',ncx,'Clusters of unnamed proteins beside arrays'),('Gut_raw_reads',nh['SRC8']['reads'],'Distance between flanks in raw reads of 13 gut samples')]
print([ (a,b.shape,list(b.columns)[:14]) for a,b,_ in T8[-8:]]); write(p8,'Supplementary Data 8. Genes beside STR arrays, families that mark insertions, and the TIGR02436 family',T8)
T10=[(r.iloc[0],X10[r.iloc[0]],r.iloc[1]) for _,r in X10['Contents'].iterrows() if r.iloc[0] in X10]
ra=RA[['sp','acc','name','product','gene','locus','cls','unit','c','r0','r1','len','plmean','low','aa','var','alleles']].rename(columns=dict(sp='proteome',acc='uniprot',cls='repeat_type',c='copies',r0='first_residue',r1='last_residue',len='protein_length',plmean='mean_confidence',low='flexible',aa='encoded_residues',var='varies_between_strains',alleles='unit_numbers'))
ig=IGd.reset_index().rename(columns=dict(prod='family',k='median_unit_bp',cp='median_copies',bp='median_gene_bp',frac='median_position',shift='share_frame_shifting')); re_=RES.rename(columns=dict(prod='family',asm='genome',k='unit_bp',cp='copies',aa='encoded_residues',H='share_histidine',HDE='share_His_Asp_Glu'))
T10+=[('Protein_structures',ra,'Repeats mapped on 12 predicted proteomes, with model confidence of the encoded residues'),('Flexible_regions',E12,'Share of repeats that encode flexible regions, with 95% intervals'),('Arrays_in_genes',ig,'Arrays wholly inside genes, by family, in 2,918 genomes'),('Arrays_in_genes_residues',re_,'Residues encoded by arrays in the families shown')]
write(p10,'Supplementary Data 10. Repeats in and between genes and along the chromosome',T10); print([(a,b.shape) for a,b,_ in T10[-4:]]); print(ig.head(3).to_string(), ra.head(2).to_string())
