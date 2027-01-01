# Steps of the search for known transposons at the insertions, in the order they were run. See README.md.
# Steps that failed or only drew figures are left out, so the numbers have gaps. The work folder is $STR_WORK/mobility.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- step 1
import pandas as pd,re,os
x=pd.ExcelFile(STR_WORK+'/mobility/mob/Tables_insertion_polymorphism.xlsx')
for s in x.sheet_names:
    d=x.parse(s,nrows=3); print(s,list(d.columns)[:14])
print(x.parse('README',header=None).to_string()[:3500])

# ---- step 2
import gzip,glob,collections,re,numpy as np,pandas as pd,pickle,itertools,sys
A0=STR_WORK+'/mobility/mob/apo/'
nm={'GCF_000317675.1':'PCC10605','GCF_002736005.1':'B-1201','GCF_009710015.1':'0216','GCF_014697365.1':'FACHB-4101','GCF_033798705.1':'AL20115','GCF_035320825.1':'UTEX3221','GCF_038630775.1':'UTEX3222','GCF_045345185.1':'AL20118'}
def fna(p):
    d={}
    for x in gzip.open(p,'rt').read().split('>')[1:]:
        h,s=x.split('\n',1); d[h.split()[0]]=s.replace('\n','').upper()
    return d
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
G={a:fna(A0+a+'.genomic.fna.gz') for a in nm}
CDS={}
for a in nm:
    L=[]
    for l in gzip.open(A0+a+'.genomic.gff.gz','rt'):
        f=l.rstrip('\n').split('\t')
        if len(f)<9 or f[2]!='CDS': continue
        at=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
        L.append((f[0],int(f[3])-1,int(f[4]),f[6],at.get('product',''),at.get('protein_id',''),at.get('locus_tag',''),'pseudo' in f[8]))
    CDS[a]=L
K=25
def uniq(g):
    c={};bad=set()
    for ct,s in g.items():
        for st,q in ((1,s),(-1,rc(s))):
            for i in range(len(q)-K+1):
                k=hash(q[i:i+K])
                if k in c: bad.add(k)
                elif st==1: c[k]=(ct,i)
                else: pass
    return c,bad
# unique kmers (both strands considered): store forward position only
def index(g):
    c={};bad=set()
    for ct,s in g.items():
        for i in range(len(s)-K+1):
            k=s[i:i+K]
            if k in c: bad.add(k)
            else: c[k]=(ct,i)
    for k in bad: del c[k]
    return c
U={}
def ins(a,b):
    """insertions present in a, absent in b"""
    ib=U[b]; out=[]
    for ct,s in G[a].items():
        prev=None
        for i in range(len(s)-K+1):
            k=s[i:i+K]; h=None
            if k in U[a]:
                x=ib.get(k); 
                if x: h=(x[0],x[1],1)
                else:
                    x=ibr[b].get(k)
                    if x: h=(x[0],x[1],-1)
            if h is None: continue
            if prev and i-prev[0]>1:
                pi,ph=prev
                if ph[0]==h[0] and ph[2]==h[2]:
                    da=i-pi; db=(h[1]-ph[1])*h[2]
                    if 0<db<K+60 and 100<da-db<9000: out.append((a,b,ct,pi,i,h[0],ph[1],h[1],h[2],da-db))
            prev=(i,h)
    return out
print('genomes',{nm[a]:(len(g),sum(map(len,g.values()))) for a,g in G.items()})
import time;t=time.time()
for a in nm: U[a]=index(G[a])
ibr={b:{rc(k):v for k,v in U[b].items()} for b in nm}
print(time.time()-t)

# ---- step 3
t=time.time()
I=[]
for a in nm:
    for b in nm:
        if a!=b: I+=ins(a,b)
I=pd.DataFrame(I,columns='a b ct i0 i1 cb p0 p1 st size'.split())
# exact ends: element in a between shared flanks; overlap (TSD) length
def refine(r):
    s=G[r.a][r.ct]; q=G[r.b][r.cb]
    if r.st==1: L=q[r.p0:r.p1+K]
    else: L=rc(q[r.p1:r.p0+K])
    S=s[r.i0:r.i1+K]
    # longest common prefix / suffix
    n=0
    while n<min(len(L),len(S)) and L[n]==S[n]: n+=1
    m=0
    while m<min(len(L),len(S)) and L[-1-m]==S[-1-m]: m+=1
    ov=n+m-len(L)
    return n,m,ov,r.i0+n-max(ov,0),r.i1+K-m
R=[refine(r) for r in I.itertuples()]
I[['n','m','ov','e0','e1']]=R   # e0..e1: element + nothing, with left repeat ending at e0+ov ; 
print(len(I),time.time()-t); print(I.ov.clip(-40,40).value_counts().sort_index().to_string())

# ---- step 4
print(len(I),time.time()-t); print(I.ov.clip(-40,40).value_counts().sort_index().to_dict())
def hits(q,p,mm):
    x=np.frombuffer(q.encode(),np.uint8); n=len(q)-len(p)+1; s=np.zeros(max(n,0),np.int16)
    for i,c in enumerate(p.encode()): s+=x[i:n+i]!=c
    return np.flatnonzero(s<=mm)
def genes(a,ct,x,y): return [c for c in CDS[a] if c[0]==ct and c[1]<y and c[2]>x]
TL='CTGACGTTACGCA'  # left end; the right end reads TGCGTAACATCAG
TRr=rc('TGCGTAACATCAG')
print(TL,TRr)
# every occurrence of either end, both strands, as an outward end
E=[]
for a in nm:
    for ct,s in G[a].items():
        for st,q in ((1,s),(-1,rc(s))):
            for e,p in (('L',TL),('R',TRr)):
                for i in hits(q,p,2): E.append((a,ct,st,e,int(i) if st==1 else len(s)-int(i),q[i-7:i+30]))
E=pd.DataFrame(E,columns='a ct st e pos seq'.split()); print(E.groupby(['a','e']).size().unstack())
# pairs: end on + strand at x, end on - strand at y>x, distance up to 9 kb
P=[]
for (a,ct),d in E.groupby(['a','ct']):
    pl=sorted(set(d[d.st==1].pos)); mi=sorted(set(d[d.st==-1].pos))
    for x in pl:
        y=[y for y in mi if x+60<y<x+9000]
        if y: P.append((a,ct,x,y[0],y[0]-x))
P=pd.DataFrame(P,columns='a ct x y len'.split()); print(len(P)); print(np.histogram(P.len,[0,200,400,600,800,1000,1300,1600,2000,3000,5000,9000]))
for r in P[P.len>900].itertuples(): print(nm[r.a],r.ct,r.x,r.y,r.len,[(g[4],g[6]) for g in genes(r.a,r.ct,r.x,r.y)])

# ---- step 6
code='''
import gzip,re,os
F=re.compile('CTGA[CT][CG]T?TACGCA'); R=re.compile('TGCGTAA?[CG][AG]TCAG')
def f(p):
    s=gzip.open(p,'rt').read(); h=s.split('\\n',1)[0]
    s=re.sub('>[^\\n]*\\n','N'*50,s).replace('\\n','').upper()
    a=[m.start() for m in F.finditer(s)]; b=[m.end() for m in R.finditer(s)]
    pr=[]
    for x in a:
        y=[y for y in b if x+60<y<x+9000]
        if y: pr.append(y[0]-x)
    return os.path.basename(p)[:15],h.split(' ',1)[1][:60],len(a),len(b),len(s),pr
'''
import os,sys,glob,pandas as pd
W=STR_WORK+'/mobility/scripts'; open(W+'/endscan1.py','w').write(code); sys.path.insert(0,W)
import endscan1
from multiprocessing import Pool
fs=sorted(glob.glob(STR_WORK+'/mobility/fna/*.fna.gz'))
with Pool(3) as p: r=p.map(endscan1.f,fs,chunksize=20)
d=pd.DataFrame(r,columns='asm name L R bp pairs'.split()); d.to_pickle(STR_WORK+'/mobility/mob/endscan.pkl')
d['np']=d.pairs.str.len(); print(len(d),(d.np>0).sum()); print(d.sort_values('np',ascending=False).head(45)[['asm','name','L','R','np','pairs']].to_string())

# ---- step 7
C=I[(I.ov>=0)&(I.ov<=16)].copy()
C['key']=[(r.a,r.ct,r.e0) for r in C.itertuples()]
D=C.sort_values('ov').drop_duplicates('key').copy()
el=[];tsd=[];pr=[]
for r in D.itertuples():
    s=G[r.a][r.ct]; el.append(s[r.e0+r.ov:r.e1]); tsd.append(s[r.e0:r.e0+r.ov])   # left repeat then element; right repeat follows? 
    pr.append(' | '.join(g[4] for g in genes(r.a,r.ct,r.e0+r.ov,r.e1) if g[1]>=r.e0-30 and g[2]<=r.e1+30))
D['tsd']=tsd; D['el']=el; D['prod']=pr
# e0..e0+ov left copy ; element e0+ov .. e1 ; check right copy
print(sum(G[r.a][r.ct][r.e1:r.e1+r.ov]==r.tsd for r in D.itertuples()),len(D))
D.to_pickle(STR_WORK+'/mobility/mob/D.pkl')
print(D.shape, (D['size']<1300).sum())
# cluster by sequence of both ends (first 40 and last 40), either strand: greedy by local alignment through blast
import subprocess,os
W=STR_WORK+'/mobility/mob/'
D=D.reset_index(drop=True)
with open(W+'el.fa','w') as f:
    for i,r in D.iterrows(): f.write(f'>{i}\n{r.el}\n')
subprocess.run(f'makeblastdb -in {W}el.fa -dbtype nucl -out {W}el >/dev/null; blastn -query {W}el.fa -db {W}el -evalue 1e-10 -word_size 11 -dust no -max_target_seqs 5000 -outfmt "6 qseqid sseqid pident length qlen slen sstrand" > {W}el.tsv',shell=True)
b=pd.read_csv(W+'el.tsv',sep='\t',names='q s id len ql sl st'.split())
b=b[(b.id>=80)&(b.len>=.8*b.ql)&(b.len>=.8*b.sl)]
par=list(range(len(D)))
def fd(x):
    while par[x]!=x: x=par[x]
    return x
for q,s in zip(b.q,b.s): par[fd(q)]=fd(s)
D['cl']=[fd(i) for i in range(len(D))]
for c,n in D.cl.value_counts().head(70).items():
    d=D[D.cl==c]
    if len(d)<2: continue
    r=d.iloc[0]; print(f"{n:3d} size {int(d['size'].median()):5d} ov {dict(d.ov.value_counts().head(4))} tsd {list(d.tsd)[:5]}\n     {r.el[:32]} .. {rc(r.el[-32:])}  {collections.Counter(d['prod']).most_common(2)}")

# ---- step 8
D['tp']=D['prod'].str.contains('transpos|recombinase|integrase|TnpB|reverse transcr|matur')
for c,d in D[D.tp].groupby('cl'):
    if len(d)<1 : continue
    print('##',c,len(d),int(d['size'].median()),collections.Counter(d['prod']).most_common(1)[0][0][:90])
    seen=set()
    for r in d.sort_values('ov',ascending=False).itertuples():
        k=(r.tsd,r.el[:20]); k2=(rc(r.tsd),rc(r.el[-20:]))
        if k in seen or k2 in seen: continue
        seen.add(k)
        if len(seen)<=5: 
            g=[x for x in genes(r.a,r.ct,r.e0,r.e1) if re.search('transp|recomb|integ|TnpB|reverse|matur',x[4])][0]
            t,e=(r.tsd,r.el) if g[3]=='+' else (rc(r.tsd),rc(r.el))
            print('   ',nm[r.a],r.size,t.ljust(16),e[:30],'..',rc(e[-30:]))
x=D[D.el.str.contains('CTGACGTTACGCAC|GTGCGTAACGTCAG')]
print(len(x)); print(x[['a','size','ov','tsd','prod']].drop_duplicates(['tsd','size']).to_string())

# ---- step 9
import os
print(os.path.exists(STR_WORK+'/mobility/mob/endscan.pkl'))
d=pd.read_pickle(STR_WORK+'/mobility/mob/endscan.pkl') if os.path.exists(STR_WORK+'/mobility/mob/endscan.pkl') else None
if d is not None:
    d['np']=d.pairs.str.len(); print(len(d),(d.np>0).sum()); print(d.sort_values('np',ascending=False).head(50)[['asm','name','L','R','np','pairs']].to_string(max_colwidth=90))

# ---- step 10
LX=pickle.load(open(STR_WORK+'/mobility/LX.pkl','rb')); print(type(LX)); LX=pd.DataFrame(LX) if not isinstance(LX,pd.DataFrame) else LX
print(LX.shape,list(LX.columns)); print(LX.phylum.value_counts().head(12).to_string())
z=np.load(STR_WORK+'/mobility/work/.cache/ncbi/genes.npz',allow_pickle=True); print({k:(z[k].shape,z[k].dtype) for k in z.files}); 
pn=z['panel']; print(pn[:2] if pn.ndim else pn.item())
AAp=pickle.load(open(STR_WORK+'/mobility/AA.pkl','rb')); print(type(AAp), [ (k,len(v)) for k,v in (AAp.items() if isinstance(AAp,dict) else [])][:20])

# ---- step 11
B=STR_WORK+'/mobility/z/STR_prokaryotes_data/7_Intermediate_files/'
for f in ['gene_screen/species.csv.gz','csv/panel_finished_genomes.csv.gz','csv/species_three_layers.csv.gz']:
    x=pd.read_csv(B+f,low_memory=False); print(f,x.shape,list(x.columns)[:40]); print(x.iloc[0].to_dict())
A=pd.read_csv(STR_WORK+'/mobility/mob/refseq_bac.tsv',sep='\t',skiprows=1,low_memory=False,quoting=3); A=A.rename(columns={A.columns[0]:'acc'})
A['genus']=A.organism_name.str.replace("'",'').str.split().str[0]
sp3=x

# ---- step 12
cy=sp3[sp3.phylum.str.startswith('Cyanobacteri',na=False)]
gn=set(cy.genus.str.split('_').str[0].dropna()); 
acc=set(cy.tip.str[3:])
c=A[(A.acc.isin(acc))|((A.genus.isin(gn))&(A.refseq_category=='reference genome'))]
print(len(cy),cy.tip.str[:6].value_counts().to_dict(),len(c),c.genome_size.sum()/1e9, c.genus.value_counts().head(12).to_dict())
have=set(os.path.basename(f)[:15] for f in glob.glob(STR_WORK+'/mobility/fna/*.fna.gz'))
nd=c[~c.acc.isin(have)]; print(len(nd))
with open(STR_WORK+'/mobility/mob/dlc.txt','w') as f:
    for r in nd.itertuples(): u=r.ftp_path.rstrip('/'); f.write(f'{r.acc} {u}/{u.split("/")[-1]}_genomic.fna.gz\n')
c.acc.to_csv(STR_WORK+'/mobility/mob/cyano.txt',index=False,header=False)
print(os.path.exists(STR_WORK+'/mobility/mob/endscan.pkl'))

# ---- step 13
# exact ends of C. aponinum copies: how far does the terminal inverted repeat go; TSD consensus; plus second class of element 'CCTGAGTTCGG'
X=pd.read_csv(STR_WORK+'/mobility/mob/aponinum_copies_with_shared_ends.csv').fillna('')
X=X.drop_duplicates(['left_flank','right_flank'])
print(len(X)); t=X[X.direct_repeat.str.len()==7].direct_repeat
print(len(t)); print(pd.DataFrame([list(a) for a in t]).apply(lambda c:c.value_counts(normalize=True)).fillna(0).round(2).to_string())
print(collections.Counter(X.direct_repeat.str.len()))
L=[s[:45] for s in X.sequence]; R=[rc(s[-45:]) for s in X.sequence]
cons=lambda S:''.join(collections.Counter(c).most_common(1)[0][0] for c in zip(*S))
a,b=cons(L),cons(R); print(a);print(''.join('|' if x==y else ' ' for x,y in zip(a,b)));print(b)
# second element
Y=D[D.el.str.contains('^CCTGAGTTCGG')|D.el.map(rc).str.contains('^CCTGAGTTCGG|^ACCTGAGTTCGG')|D.el.str.contains('^ACCT[CG]A[GA]TTCGG')]
for r in Y.sort_values('ov').drop_duplicates(['tsd','size']).itertuples(): 
    e,t=(r.el,r.tsd) if 'GAGTTCGG' in r.el[:15] else (rc(r.el),rc(r.tsd)); print(nm[r.a],r.size,t.ljust(12),e[:40],rc(e[-40:]),r.prod)
print(max(Y.el,key=len))

# ---- step 14
print(X[X.length<260][['strain','length','direct_repeat','sequence']].drop_duplicates('sequence').to_string(max_colwidth=300))
print(max(X[X.gene!=''].sequence,key=len)); q=X[(X.gene!='')&(X.length==539)].sequence.iloc[0] if (X.length==539).any() else ''; print(q)
# size of alignment of family-2 to end-family elements
print(sum('GAGTTCGG' in s for s in X.sequence),sum('AGTTCGGTTTAAGAATAT' in s for s in X.sequence),sum('CGAACTGAGGT' in s for s in X.sequence))

# ---- step 15
IS={}
for x in open(STR_WORK+'/mobility/mob/isf/IS.fna').read().split('>')[1:]:
    h,s=x.split('\n',1); IS[h.split()[0]]=s.replace('\n','').upper()
IC=pd.read_csv(STR_WORK+'/mobility/mob/isf/IS.csv').drop_duplicates('Name').set_index('Name')
def endscore(p,q,k=16):
    # weighted match of the outermost k bases, allowing one 1-bp slip
    w=np.linspace(1.4,.6,k); best=-9
    for d in (0,1,-1):
        P,Q=p,q
        if d==1: P=p[1:]
        if d==-1: Q=q[1:]
        n=min(k,len(P),len(Q)); m=sum(w[i]*(1 if P[i]==Q[i] else -.6) for i in range(n))-(1 if d else 0)
        best=max(best,m)
    return best
def scan(a,b,top=12,show=True):
    res=[]
    for n,s in IS.items():
        l,r=s[:20],rc(s[-20:])
        x=max(endscore(a,l)+endscore(b,r),endscore(a,r)+endscore(b,l)); res.append((x,n,l,r))
    res.sort(reverse=True)
    if show:
        for x,n,l,r in res[:top]:
            nn=n.split('_')[0]; i=IC.loc[nn] if nn in IC.index else {}
            print(round(x,1),n,l,r,'DR',i.get('DR'),'IR',i.get('IR'),i.get('Origin'),i.get('Length'))
    return res
a,b='CTGACGTTACGCACTTATTG','CTGATGTTACGCAAAAAGAT'
r1=scan(a,b)
import random
random.seed(0); nul=[]
for _ in range(20):
    p=list(a[:16]);random.shuffle(p); q=''.join(p[int(j)] for j in range(16)); 
    nul.append(scan(q+a[16:],q[:4]+b[4:5]+q[5:16]+b[16:],show=False)[0][0])
print('null best',sorted(np.round(nul,1)))
print('--- family 2'); r2=scan('ACCTGAGTTCGGGATAAATT','ACCTCAGTTCGGTTTAAGAA')
r2=scan('CCTGAGTTCGGGATAAATTT','CCTCAGTTCGGTTTAAGAAT')

# ---- step 16
print(IC.Group.value_counts().filter(like='Aba11'))
for n,s in IS.items():
    if 'ISAba11' in n: 
        i=IC.loc[n.split('_')[0]] if n.split('_')[0] in IC.index else {}
        print(n,s[:26],rc(s[-26:]),'DR',i.get('DR'),'IR',i.get('IR'),i.get('Origin'),len(s))
import urllib.request
E=IS['ISAeme11_IS701_ISAba11']; open(STR_WORK+'/mobility/mob/aeme.fna','w').write('>ISAeme11\n'+E+'\n')
from Bio.Seq import Seq
orf=max((p for f in range(3) for st in (E,rc(E)) for p in str(Seq(st[f:len(st)-(len(st)-f)%3]).translate()).split('*')),key=len); print(len(orf),orf)
open(STR_WORK+'/mobility/mob/aeme.faa','w').write('>ISAeme11\n'+orf+'\n')
W=STR_WORK+'/mobility/mob/'
subprocess.run(f"cd {W}apo; for f in *.protein.faa.gz; do zcat $f; done > ../apo.faa; cd ..; makeblastdb -in apo.faa -dbtype prot -out apop >/dev/null; blastp -query aeme.faa -db apop -evalue 10 -outfmt '6 sseqid pident length qstart qend evalue stitle' | sort -u",shell=True)
print(subprocess.run(f"cd {W}; blastp -query aeme.faa -db apop -evalue 10 -outfmt '6 sseqid pident length qstart qend evalue stitle' | sort -u",shell=True,capture_output=True,text=True).stdout)
lb=[f for f in os.listdir(STR_WORK+'/mobility/mob/cy')]; print(len(lb), os.path.exists(STR_WORK+'/mobility/mob/endscan.pkl'))

# ---- step 17
es=pd.read_pickle(STR_WORK+'/mobility/mob/endscan.pkl')
F_=re.compile('CTGA[CT][CG]T?TACGCA'); R_=re.compile('TGCGTAA?[CG][AG]TCAG')
print(es[es.pairs.str.len()>0].to_string(max_colwidth=100))
def longorf(s):
    b=('',0,0)
    for st,q in ((1,s),(-1,rc(s))):
        for f in range(3):
            t=q[f:]; t=t[:len(t)//3*3]
            for p in str(Seq(t).translate(table=11)).split('*'):
                k=re.search('[MVL]',p)
                if k and len(p)-k.start()>len(b[0]): b=('M'+p[k.start()+1:],st,0)
    return b
FL=[]
for r in es[es.pairs.str.len()>0].itertuples():
    for ct,s in fna(f'{STR_WORK}/mobility/fna/{r.asm}.fna.gz').items():
        A_=[m.start() for m in F_.finditer(s)]; B_=[m.end() for m in R_.finditer(s)]
        for x in A_:
            y=[y for y in B_ if x+60<y<x+9000]
            if y:
                y=y[0]; tn=max((n for n in range(4,10) if s[x-n:x]==s[y:y+n]),default=0); FL.append((r.asm,r.name,ct,x,y,y-x,s[x-tn:x],s[x:y],longorf(s[x:y])[0]))
FL=pd.DataFrame(FL,columns='asm name ct x y len tsd seq orf'.split()); FL['ol']=FL.orf.str.len()
q=FL[~FL.name.str.contains('aponinum')&FL.len.between(80,2300)]
for (a,n),d in q.groupby(['asm','name']): print(a,n[:40],[(r.len,r.ol,r.tsd) for r in d.itertuples()][:14])

# ---- step 18
f1=FL[(FL.ol>330)&(FL.len<1300)&~FL.name.str.contains('aponinum')].drop_duplicates('orf')
print(len(f1),f1[['asm','name','len','tsd','ol']].to_string())
with open(W+'tnp.faa','w') as f:
    f.write('>ISAeme11\n'+orf+'\n')
    for i,r in f1.iterrows(): f.write(f'>{r.asm}|{i}\n{r.orf}\n')
al=subprocess.run(f'cd {W}; mafft --auto --quiet tnp.faa',shell=True,capture_output=True,text=True).stdout
print(al[:12000] if len(f1)<10 else '')
print([os.path.basename(x) for x in glob.glob(STR_WORK+'/mobility/cdd/*')][:20], glob.glob(STR_WORK+'/mobility/hmm/*')[:20], glob.glob(STR_WORK+'/mobility/*.hmm'))
print([(nm[r.a],) for r in []])
# are the short internal elements TIGR02436?
q=FL[~FL.name.str.contains('aponinum')&FL.len.between(80,2300)&(FL.ol>70)&(FL.ol<330)]
for i,r in q.iterrows(): print(i,r.asm,r['name'][:30],r.len,r.tsd,r.orf[:140])

# ---- step 19
sh=lambda c:subprocess.run(c,shell=True,capture_output=True,text=True)
rep=f1.drop_duplicates('name'); 
with open(W+'tq.faa','w') as f:
    f.write('>ISAeme11\n'+orf+'\n'); [f.write(f'>{r.asm}_{r["name"].split()[0]}\n{r.orf}\n') for i,r in rep.iterrows()]
r=sh(f"cd {W}; rpsblast -query tq.faa -db {STR_WORK}/mobility/cdd/Pfam -evalue 0.01 -outfmt '6 qseqid stitle evalue qstart qend sstart send'"); print(r.stdout[:6000],r.stderr[:500])
sh(f"cd {W}apo; for f in *.genomic.fna.gz; do zcat $f; done > ../apo.fna; cd ..; makeblastdb -in apo.fna -dbtype nucl -out apon")
r=sh(f"cd {W}; tblastn -query tq.faa -db apon -evalue 1 -seg no -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue' | sort -k9,9g | head -40"); print(r.stdout)
r=sh(f"cd {W}; blastp -query tq.faa -subject tq.faa -outfmt '6 qseqid sseqid pident length evalue' | awk '$1<$2' | head -60"); print(r.stdout)

# ---- step 20
a='GCF_038630775.1'; ct='NZ_CP141255.1'; s=G[a][ct]
print([(g[1],g[2],g[3],g[4],g[6]) for g in genes(a,ct,3456500,3460500)])
reg=s[3457500:3459300]; print(reg)
for st,q in ((1,s),(-1,rc(s))):
    for e,p in (('L',TL),('R',TRr)):
        for i in hits(q,p,4):
            pos=i if st==1 else len(s)-i
            if 3456000<pos<3461000: print(e,st,pos,q[i-9:i+32])
print([ (r.x,r.y,r.len) for r in P[P.ct==ct].itertuples() if 3450000<r.x<3465000])
# protein pieces
for f in range(3):
    print(f,str(Seq(s[3457900+f:3458900+f][:999]).translate()))
# is this locus shared with other strains?
for b in nm:
    if b==a: continue
    for x in I[(I.a==a)&(I.b==b)&(I.e0<3458659)&(I.e1>3458219)].itertuples(): print(nm[b],x.e0,x.e1,x.size,x.ov)

# ---- step 21
TIP=set()
rows=[]
for n,s in IS.items():
    nn=n.split('_')[0]; i=IC.loc[nn] if nn in IC.index else {}
    l,r=s[:14],rc(s[-14:]); im=sum(x==y for x,y in zip(l,r))
    rows.append((nn,n.split('_')[1] if '_' in n else '',n.split('_')[-1],l,r,im,i.get('DR'),i.get('Origin'),len(s)))
T=pd.DataFrame(rows,columns='name fam grp l r im dr origin len'.split()); T=T[T.im>=9]; print(len(T),T.fam.value_counts().head(30).to_dict())
fams=['TIGR02436','GxxExxY','DUF559']; print(LX.fam2.value_counts().to_dict(), LX.fam.value_counts().to_dict())
code='''
import numpy as np
C=np.full(256,4,np.uint8)
for i,c in enumerate(b'ACGT'): C[c]=i
def enc(s): return C[np.frombuffer(s.encode(),np.uint8)]
def best(reg,TT,k=14):
    """reg: encoded sequence, TT: tips (n x k); returns match counts tips x positions"""
    n=len(reg)-k+1
    if n<=0: return np.zeros((len(TT),0),np.int8)
    m=np.zeros((len(TT),n),np.int8)
    for j in range(k): m+=(TT[:,j][:,None]==reg[j:j+n][None,:])
    return m
'''
open((STR_WORK+'/mobility/scripts')+'/tipscan.py','w').write(code); sys.path.insert(0,STR_WORK+'/mobility/scripts'); import tipscan,importlib; importlib.reload(tipscan); from tipscan import *
x=LX.iloc[0]; print(len(x.seq),x.a,x.b,x.es,x.ee,x.gu,x.gd,x.u0,x.u1,x.v0,x.v1,x.st, x.seq[x.a:x.a+3])
print(len(os.listdir(STR_WORK+'/mobility/mob/cy')))

# ---- step 22
cs='''
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#define K 14
/* seqs: codes 0-3, 4=N. tips: 2-bit packed, tl[i], tr[i] (outward-end first). For each locus and each tip pair, best left hit of tl on + strand in L region and of tr on - strand in R region, and swapped */
static int dist(uint32_t a,uint32_t b){uint32_t x=a^b; x=(x|(x>>1))&0x5555555; return __builtin_popcount(x);}
void scan(const uint8_t*s,const int64_t*off,int nl,const int32_t*L0,const int32_t*L1,const int32_t*R0,const int32_t*R1,const uint32_t*tl,const uint32_t*tr,int nt,int lim,int32_t*out,int maxout,int32_t*nout,int32_t*bestscore){
 int no=0; uint32_t*fw=malloc(4*4000),*rv=malloc(4*4000);
 for(int g=0;g<nl;g++){const uint8_t*q=s+off[g]; int nf=0,nr=0; int*pf=malloc(4*4000),*pr=malloc(4*4000);
  for(int i=L0[g];i+K<=L1[g];i++){uint32_t v=0;int ok=1;for(int j=0;j<K;j++){if(q[i+j]>3){ok=0;break;}v=(v<<2)|q[i+j];} if(ok){fw[nf]=v;pf[nf++]=i;}}
  for(int i=R0[g];i+K<=R1[g];i++){uint32_t v=0;int ok=1;for(int j=0;j<K;j++){if(q[i+K-1-j]>3){ok=0;break;}v=(v<<2)|(3-q[i+K-1-j]);} if(ok){rv[nr]=v;pr[nr++]=i+K;}}
  int bs=99;
  for(int t=0;t<nt;t++){
    int a1=99,a2=99,b1=99,b2=99,p1=0,p2=0,r1=0,r2=0;
    for(int i=0;i<nf;i++){int d=dist(fw[i],tl[t]); if(d<a1){a1=d;p1=pf[i];} d=dist(fw[i],tr[t]); if(d<a2){a2=d;p2=pf[i];}}
    if(a1>lim&&a2>lim) continue;
    for(int i=0;i<nr;i++){int d=dist(rv[i],tr[t]); if(d<b1){b1=d;r1=pr[i];} d=dist(rv[i],tl[t]); if(d<b2){b2=d;r2=pr[i];}}
    int s1=a1+b1,s2=a2+b2,o=0,S=s1,x=p1,y=r1; if(s2<s1){S=s2;x=p2;y=r2;o=1;}
    if(S<bs)bs=S;
    if(S<=lim&&no<maxout){int32_t*z=out+6*no;z[0]=g;z[1]=t;z[2]=S;z[3]=x;z[4]=y;z[5]=o;no++;}
  }
  bestscore[g]=bs; free(pf);free(pr);
 }
 *nout=no; free(fw);free(rv);
}
'''
open(W+'ts.c','w').write(cs); print(sh(f'gcc -O3 -march=native -shared -fPIC -o {W}ts.so {W}ts.c').stderr)
import ctypes,threading
from numpy.ctypeslib import ndpointer
ts=ctypes.CDLL(W+'ts.so')
def pack(t): 
    v=0
    for c in t: v=(v<<2)|'ACGT'.index(c)
    return v
def runscan(seqs,a_,b_,TL_,TR_,lim=5,win=600,nth=4,maxout=4000000):
    n=len(seqs); bs=np.zeros(n,np.int32); res=[]
    tl=np.array([pack(x) for x in TL_],np.uint32); tr=np.array([pack(x) for x in TR_],np.uint32)
    def job(k):
        ix=np.arange(k,n,nth); e=[enc(seqs[i]) for i in ix]; off=np.r_[0,np.cumsum([len(x) for x in e])].astype(np.int64); s=np.concatenate(e)
        A_=np.array([a_[i] for i in ix]);B_=np.array([b_[i] for i in ix]);LN=np.array([len(x) for x in e])
        L0=np.maximum(0,A_-win).astype(np.int32);L1=(A_+3).astype(np.int32);R0=(B_-3).astype(np.int32);R1=np.minimum(LN,B_+win).astype(np.int32)
        out=np.zeros((maxout,6),np.int32); no=ctypes.c_int32(0); bb=np.zeros(len(ix),np.int32)
        P_=lambda x:x.ctypes.data_as(ctypes.c_void_p)
        ts.scan(P_(s),P_(off),len(ix),P_(L0),P_(L1),P_(R0),P_(R1),P_(tl),P_(tr),len(tl),lim,P_(out),maxout,ctypes.byref(no),P_(bb))
        o=out[:no.value].copy(); o[:,0]=ix[o[:,0]]; res.append(o); bs[ix]=bb
    th=[threading.Thread(target=job,args=(k,)) for k in range(nth)]; [t.start() for t in th]; [t.join() for t in th]
    return np.concatenate(res),bs
T=T[T.l.str.fullmatch('[ACGT]+')&T.r.str.fullmatch('[ACGT]+')].reset_index(drop=True)
Z=LX[LX.fam2.isin(['TIGR02436','GxxExxY','DUF559','Avd'])].reset_index(drop=True)
t0=time.time(); sm=Z.sample(400,random_state=1); o,bb=runscan(list(sm.seq),list(sm.a),list(sm.b),T.l,T.r); print(time.time()-t0,len(o),np.bincount(bb))

# ---- step 23
t0=time.time()
o,bb=runscan(list(Z.seq),list(Z.a),list(Z.b),T.l,T.r)
O=pd.DataFrame(o,columns='g t d x y sw'.split())
nullc=[]
rng=np.random.default_rng(1); NB=[]
for rpt in range(6):
    if rpt==0: pm=list(range(13,-1,-1))
    else: pm=list(rng.permutation(14))
    f=lambda s:''.join(s[i] for i in pm)
    o2,b2=runscan(list(Z.seq),list(Z.a),list(Z.b),T.l.map(f),T.r.map(f)); q=pd.DataFrame(o2,columns='g t d x y sw'.split()); q['rep']=rpt; NB.append(q); nullc.append(np.bincount(np.minimum(b2,9),minlength=10))
print(time.time()-t0); print('obs ',np.bincount(np.minimum(bb,9),minlength=10)); print(np.array(nullc))
NBd=pd.concat(NB)
O['fam']=T.fam.values[O.t]; O['grp']=T.grp.values[O.t]; NBd['fam']=T.fam.values[NBd.t]; O['prot']=Z.fam2.values[O.g]
for lim in (2,3,4):
    a1=O[O.d<=lim].groupby('fam').g.nunique(); b1=NBd[NBd.d<=lim].groupby(['fam','rep']).g.nunique().groupby('fam').sum()/6
    print(lim); print(pd.DataFrame({'obs':a1,'null':b1}).fillna(0).assign(r=lambda x:x.obs/(x.null+.5)).sort_values('r',ascending=False).round(2).head(14).to_string())

# ---- step 24
import os,sys,glob,pandas as pd,subprocess
W=STR_WORK+'/mobility/mob/'
sys.path.insert(0,STR_WORK+'/mobility/scripts')
import endscan1
from multiprocessing import Pool
fs=sorted(glob.glob(W+'cy/*.fna.gz'))
with Pool(2) as p: r=p.map(endscan1.f,fs,chunksize=20)
d=pd.DataFrame(r,columns='asm name L R bp pairs'.split()); d.to_pickle(W+'endscan_cy.pkl'); d['np']=d.pairs.str.len()
print(d[d.np>0].sort_values('np',ascending=False).drop(columns='bp').to_string(max_colwidth=120))
cy=[l.strip() for l in open(W+'cyano.txt')]
ff=[(W+'cy/'+a if os.path.exists(W+'cy/'+a+'.fna.gz') else (STR_WORK+'/mobility/fna/')+a)+'.fna.gz' for a in cy]; ff=[f for f in ff if os.path.exists(f)]
open(W+'cyfiles.txt','w').write('\n'.join(ff)+'\n'); print(len(ff))
print(subprocess.run(f"cd {W}; for f in $(cat cyfiles.txt); do a=$(basename $f .fna.gz); zcat $f | sed \"s/^>/>$a|/\"; done > cyall.fna; makeblastdb -in cyall.fna -dbtype nucl -out cyall | tail -1; tblastn -query tq.faa -db cyall -evalue 1e-5 -seg no -num_threads 2 -max_target_seqs 5000 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sframe' > cy_tnp.tsv; wc -l cy_tnp.tsv",shell=True,capture_output=True,text=True))

# ---- step 25
# near-identical elements in different places: all loci against all loci, gene +-1.2 kb
t0=time.time()
with open(W+'Z.fa','w') as f:
    for i,(s,a_,b_) in enumerate(zip(Z.seq,Z.a,Z.b)): lo=max(0,a_-1200); f.write(f'>{i}_{lo}\n{s[lo:b_+1200]}\n')
r=sh(f"cd {W}; makeblastdb -in Z.fa -dbtype nucl -out Zdb >/dev/null; blastn -query Z.fa -db Zdb -task blastn -word_size 20 -strand both -dust no -evalue 1e-20 -perc_identity 85 -num_threads 3 -max_target_seqs 500 -outfmt '6 qseqid sseqid pident length qstart qend sstart send sstrand' > Z.tsv; wc -l Z.tsv"); print(r.stdout,r.stderr[:300],time.time()-t0)

# ---- step 26
O['asm']=Z.asm.values[O.g]; O['genus']=Z.genus.values[O.g]; O['name']=T.name.values[O.t]
q=O[(O.d<=3)].copy()
def tsd_at(s,x,y,lo=3,hi=12): return max((n for n in range(lo,hi+1) if x>=n and s[x-n:x]==s[y:y+n]),default=0)
q['tsd']=[Z.seq[g][x-tsd_at(Z.seq[g],x,y):x] for g,x,y in zip(q.g,q.x,q.y)]
q['le']=[Z.seq[g][x:x+16] for g,x in zip(q.g,q.x)]; q['re']=[rc(Z.seq[g][y-16:y]) for g,y in zip(q.g,q.y)]; q['len']=q.y-q.x; q['dr']=T.dr.values[q.t]
q['offL']=q.x-Z.es.values[q.g]; q['offR']=q.y-Z.ee.values[q.g]
print(q.sort_values('d').drop_duplicates(['g','fam']).sort_values(['fam','d'])[['g','prot','genus','name','fam','grp','d','len','tsd','dr','le','re','offL','offR']].to_string())

# ---- step 27
DRl={}
dr=pd.to_numeric(T.dr.astype(str).str.extract(r'(\d+)')[0],errors='coerce')
fmed=dr.groupby(T.fam).median(); print(fmed.to_dict())
T['drn']=dr
def tsdlen(s,x,y):
    # longest exact repeat, allowing the repeat to start up to 1 base off each end
    best=0
    for n in range(4,14):
        if x>=n and s[x-n:x]==s[y:y+n]: best=n
    return best
def addt(q):
    q=q[q.d<=4].copy(); q['tl']=[tsdlen(Z.seq[g],x,y) for g,x,y in zip(q.g,q.x,q.y)]
    q['fam']=T.fam.values[q.t]; q['drn']=T.drn.values[q.t]; q['len']=q.y-q.x
    q['ok']=(q.tl>=5)&((q.tl-q.drn.fillna(q.fam.map(fmed))).abs()<=1)
    return q
Oa=addt(O); Na=addt(NBd)
print('loci with TSD of the right length, d<=4: obs',Oa[Oa.ok].g.nunique(),'null per rep',Na[Na.ok].groupby('rep').g.nunique().to_dict())
print(Oa[Oa.ok].groupby('fam').g.nunique().to_dict()); print(Na[Na.ok].groupby('fam').g.nunique().to_dict(),'(6 reps)')
u=Oa[Oa.ok].sort_values('d').drop_duplicates('g')
for r in u.itertuples():
    z_=Z.iloc[r.g]; s=z_.seq; print(r.g,z_.fam2,z_.genus,z_.asm,T.name[r.t],r.fam,r.d,r.len,s[r.x-r.tl:r.x],s[r.x:r.x+16],rc(s[r.y-16:r.y]),'off',r.x-z_.es if z_.es==z_.es else None,r.y-z_.ee if z_.ee==z_.ee else None)

# ---- step 28
print(T[T.fam=='ISLre2'].groupby('dr').size().to_dict()); print(T[(T.fam=='ISAs1')].dr.value_counts().head(5).to_dict())
zz=pd.read_csv(W+'Z.tsv',sep='\t',names='q s id len qs qe ss se st'.split())
for c in 'qs': zz[[c+'i',c+'o']]=zz[c].str.split('_',expand=True).astype(int)
zz=zz[zz.qi!=zz.si]
zz['x']=zz.qs-1+zz.qo; zz['y']=zz.qe+zz.qo
a_=Z.a.values;b_=Z.b.values;Ln=Z.seq.str.len().values
zz['x2']=np.minimum(zz.ss,zz.se)-1+zz.so; zz['y2']=np.maximum(zz.ss,zz.se)+zz.so
E1=lambda i,x,y:(x<=a_[i]+20)&(y>=b_[i]-20)&(x>np.maximum(0,a_[i]-1200)+60)&(y<np.minimum(Ln[i],b_[i]+1200)-60)
m=zz[E1(zz.qi.values,zz.x.values,zz.y.values)&E1(zz.si.values,zz.x2.values,zz.y2.values)&(zz.id>=88)]
# flanks must be unrelated: element shorter than neighbours' gene bodies -> both ends lie between or within 40 bp of the gene's neighbours
m=m.copy(); g1=Z.genus.values
m['near']=[(x>=a_[i]-Z.gu.values[i]-60)&(y<=b_[i]+Z.gd.values[i]+60) for i,x,y in zip(m.qi,m.x,m.y)]
print(len(m),m.near.sum())
k=m[m.near]; print(k.qi.nunique()); 
R_=[]
for i,d in k.groupby('qi'):
    z_=Z.iloc[i]; 
    # best supported ends: mode over partners
    X_=collections.Counter(d.x).most_common(1)[0]; Y_=collections.Counter(d.y).most_common(1)[0]; x,y=X_[0],Y_[0]; s=z_.seq
    R_.append((i,z_.fam2,z_.genus,z_.asm,len(d),round(d.id.max(),1),(Z.asm.values[d.si]==z_.asm).sum(),y-x,x,y,s[x-10:x],s[x:x+24],rc(s[y-24:y]),s[y:y+10]))
R_=pd.DataFrame(R_,columns='g prot genus asm n id same len x y fl le re fr'.split())
print(R_.groupby(['prot','genus']).agg(n=('g','size'),g=('asm','nunique'),id=('id','max'),same=('same','max'),len=('len','median'),le=('le','first'),re=('re','first')).sort_values('n',ascending=False).head(80).to_string())

# ---- step 29
def tt(Ls,xc,Rs,yc,w=45):
    """best terminal inverted repeat (14 bp) with an exact direct repeat of 5-12 bp just outside, near xc in Ls and yc in Rs"""
    best=(0,)
    for x in range(max(13,xc-w),min(len(Ls)-15,xc+w)):
        e=Ls[x:x+14]
        for y in range(max(15,yc-w),min(len(Rs)-13,yc+w)):
            if Ls[x-5:x]!=Rs[y:y+5] and Ls[x-1]!=Rs[y+4]: continue
            n=0
            for k_ in range(12,4,-1):
                if Ls[x-k_:x]==Rs[y:y+k_]: n=k_;break
            if not n: continue
            m_=sum(p==q for p,q in zip(e,rc(Rs[y-14:y])))
            sc=m_*1.0+n*.8
            if sc>best[0]: best=(sc,m_,n,x,y)
    return best
t0=time.time(); base=R_[R_.prot!='Avd'].reset_index(drop=True)
rng=np.random.default_rng(3); ob=[];nu=[]
S=Z.seq.values
for i,r in enumerate(base.itertuples()):
    ob.append(tt(S[r.g],r.x,S[r.g],r.y))
    for _ in range(2):
        j=rng.integers(len(base)); q_=base.iloc[j]
        while q_.genus==r.genus: q_=base.iloc[rng.integers(len(base))]
        nu.append(tt(S[r.g],r.x,S[q_.g],q_.y)[0])
base['sc']=[o_[0] for o_ in ob]; base['det']=ob; nu=np.array(nu); print(time.time()-t0)
for c in (12,13,14,15,16,17,18): print(c,(base.sc>=c).sum(),round((nu>=c).mean()*len(base),1))
for r in base[base.sc>=14.5].sort_values('sc',ascending=False).itertuples():
    _,m_,n,x,y=r.det; s=S[r.g]; print(r.g,r.prot,r.genus,r.asm,'n',r.n,'id',r.id,'same',r.same,'len',y-x,'tir',m_,'tsd',s[x-n:x],s[x:x+22],rc(s[y-22:y]))

# ---- step 30
Gn=z['G']; pl=z['pl']; print(Gn[:3]); 
tpi=np.array([bool(re.search(r'transpos|IS\d+ family|ISL3|ISAs1|ISNCY|ISKra4|ISLre2|ISAzo13|insertion element|integrase catalytic',str(p))) and not re.search('RNA-guided|TnpB|Rpn|regulator|resolvase|helper',str(p)) for p in pl]); print(tpi.sum(), [pl[i] for i in np.flatnonzero(tpi)[:60:4]])
gi={a:i for i,a in enumerate(pn)}
As=[a for a in Z.asm.unique()]; print(len(As),sum(a in gi for a in As))
gid=Gn[:,0]; print('sorted',np.all(np.diff(gid)>=0))
st_=np.searchsorted(gid,np.arange(len(pn)+1))
# check replicon order
ok=0;n=0
for r in Z[Z.asm.isin(gi)].sample(60,random_state=2).itertuples():
    g=gi[r.asm]; X_=Gn[st_[g]:st_[g+1]]; h=X_[(X_[:,2]==r.s)|(X_[:,2]==r.s-1)|(X_[:,3]==r.e)]
    names=list(fna(f'{STR_WORK}/mobility/fna/{r.asm}.fna.gz').keys()) if os.path.exists(f'{STR_WORK}/mobility/fna/{r.asm}.fna.gz') else []
    n+=1; ok+=any(names[k]==r.ctg for k in h[:,1] if k<len(names))
print(ok,n, sum(os.path.exists(f'{STR_WORK}/mobility/fna/{a}.fna.gz') for a in As))

# ---- step 31
code='''
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')
import gzip,re,numpy as np,collections
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def fna(p):
    d={}
    for x in gzip.open(p,'rt').read().split('>')[1:]:
        h,s=x.split('\\n',1); d[h.split()[0]]=s.replace('\\n','').upper()
    return d
def ends(L,R,mt=8,kt=5):
    """L: sequence to the left of (and into) the gene, R: from inside the gene to the right. All (x,y): exact direct repeat of kt..13 bp outside, terminal inverted repeat with at least mt of 14 matches"""
    ix=collections.defaultdict(list)
    for y in range(14,len(R)-kt+1): ix[R[y:y+kt]].append(y)
    o=[]
    for x in range(kt,len(L)-14):
        w=L[x:x+14]
        for y in ix.get(L[x-kt:x],()):   # repeat of exactly kt read outwards on the left is L[x-kt:x]; longer repeats handled below
            pass
        for n in range(13,kt-1,-1):
            if x<n: continue
            t=L[x-n:x]
            for y in ix.get(t[:kt],()):
                if R[y:y+n]==t:
                    e=rc(R[y-14:y]); m=sum(a==b for a,b in zip(w,e))
                    if m>=mt: o.append((x,y,n,m,w,e))
    b={}
    for t in o:
        if (t[0],t[1]) not in b or b[(t[0],t[1])][2]<t[2]: b[(t[0],t[1])]=t
    return list(b.values())
def job(a):
    acc,genes=a   # genes: replicon index,start,end,strand,product
    g=list(fna(f'{STR_WORK}/mobility/fna/{acc}.fna.gz').values()); out=[]
    for k,s,e,st,p in genes:
        if k>=len(g): continue
        q=g[k]; L=q[max(0,s-500):s+20]; R=q[e-20:e+500]
        for x,y,n,m,w,v in ends(L,R,9,4):
            out.append((acc,k,s,e,p,max(0,s-500)+x,e-20+y,n,m,w,v))
    return out
'''
open((STR_WORK+'/mobility/scripts')+'/tnpends.py','w').write(code)
Zl=[]
sys.path.insert(0,STR_WORK+'/mobility/scripts'); import tnpends; importlib.reload(tnpends)
jobs=[]
for a_c in As:
    g=gi[a_c]; X_=Gn[st_[g]:st_[g+1]]; X_=X_[tpi[X_[:,5]]]
    if len(X_): jobs.append((a_c,[(int(h[1]),int(h[2]),int(h[3]),int(h[4]),str(pl[h[5]])) for h in X_]))
print(len(jobs),sum(len(j[1]) for j in jobs))
from multiprocessing import Pool
t0=time.time()
with Pool(4) as p: tn=[x for r in p.imap_unordered(tnpends.job,jobs,chunksize=8) for x in r]
TE=pd.DataFrame(tn,columns='asm k s e prod x y n m w v'.split()); TE.to_pickle(W+'TE.pkl'); print(len(TE),time.time()-t0)
el=[]
for i,(s,a1,b1,gu,gd) in enumerate(zip(Z.seq,Z.a,Z.b,Z.gu,Z.gd)):
    lo=max(0,a1-int(min(max(gu,0),500))-60); hi=min(len(s),b1+int(min(max(gd,0),500))+60)
    for x,y,n,m,w,v in tnpends.ends(s[lo:a1+10],s[b1-10:hi],8,5): el.append((i,lo+x,b1-10+y,n,m,w,v))
EL=pd.DataFrame(el,columns='g x y n m w v'.split()); EL['asm']=Z.asm.values[EL.g]; EL.to_pickle(W+'EL.pkl'); print(len(EL),EL.g.nunique(),time.time()-t0)

# ---- step 32
def dm(A_,B_):  # mismatches between arrays of encoded 14-mers
    return (A_[:,None,:]!=B_[None,:,:]).sum(2)
encs=lambda S:np.array([np.frombuffer(s.encode(),np.uint8) for s in S]) if len(S) else np.zeros((0,14),np.uint8)
tb={a:(encs(d.w),encs(d.v),d.n.values,d.index.values) for a,d in TE.groupby('asm')}
tbr={}  # null: reversed 14-mers keep composition
eb={a:(encs(d.w),encs(d.v),d.n.values,d.index.values) for a,d in EL.groupby('asm')}
def match(ea,tb_,lim=5):
    out=[]
    for a,(w,v,n,ix) in eb.items():
        b=ea(a)
        if b not in tb_: continue
        W2,V2,N2,I2=tb_[b]
        d1=dm(w,W2)+dm(v,V2); d2=dm(w,V2)+dm(v,W2); d=np.minimum(d1,d2); d=np.where(np.abs(n[:,None]-N2[None,:])<=1,d,99)
        for i,j in zip(*np.where(d<=lim)): out.append((ix[i],I2[j],int(d[i,j])))
    return pd.DataFrame(out,columns='e t d'.split())
obs=match(lambda a:a,tb); keys=list(tb)
nl=[]
# null 1: transposons of another genome of the same phylum; null 2: own transposons with 14-mers reversed
phy=dict(zip(Z.asm,Z.phylum)); bp_=collections.defaultdict(list); [bp_[phy[a]].append(a) for a in keys]
for s_ in range(5):
    r_=np.random.default_rng(s_); q=match(lambda a:r_.choice(bp_[phy[a]]) if len(bp_[phy[a]]) else a,tb); nl.append(q)
rv={a:(w[:,::-1],v[:,::-1],n,ix) for a,(w,v,n,ix) in tb.items()}; nr=match(lambda a:a,rv)
G_=EL.g
for L_ in range(0,6): print(L_,'obs loci',G_[obs[obs.d<=L_].e].nunique(),'other genome',[G_[q[q.d<=L_].e].nunique() for q in nl],'reversed',G_[nr[nr.d<=L_].e].nunique())
ob_=obs.merge(EL.add_prefix('e_'),left_on='e',right_index=True).merge(TE.add_prefix('t_'),left_on='t',right_index=True)
ob_['prot']=Z.fam2.values[ob_.e_g];ob_['genus']=Z.genus.values[ob_.e_g]
u=ob_[ob_.d<=4].sort_values('d').drop_duplicates('e_g'); print(len(u)); print(u[['e_g','prot','genus','asm' if 'asm' in u else 'e_asm','d','e_n','e_m','e_w','e_v','t_w','t_v','t_n','t_m','t_prod']].assign(el=u.e_y-u.e_x,tl=u.t_y-u.t_x).sort_values(['prot','genus']).to_string())

# ---- step 33
import sys,os,re
sys.path.insert(0,STR_WORK+'/mobility/scripts'); from tnpends import *
import endscan1
g=fna(STR_WORK+'/mobility/mob/cy/GCF_000332195.1.fna.gz')
for n,s in g.items():
    A=[m.start() for m in endscan1.F.finditer(s)];B=[m.end() for m in endscan1.R.finditer(s)]
    for x in A:
        y=[y for y in B if x+60<y<x+9000]
        if y:
            y=y[0]; t=max((k for k in range(4,10) if s[x-k:x]==s[y:y+k]),default=0); print(n,x,y,y-x,s[x-t:x],s[x:x+26],rc(s[y-26:y]))
            if y-x>900: print(s[x:y])

# ---- step 34
for r in u.itertuples():
    z_=Z.iloc[r.e_g]; g=gi[z_.asm]; names=list(fna(f'{STR_WORK}/mobility/fna/{z_.asm}.fna.gz')); same=names[r.t_k]==z_.ctg and abs(r.t_s-z_.s)<4000
    if not same: print(r.e_g,r.prot,r.genus,r.d,r.t_prod,'SEPARATE')
def tiphits(q,p,mm): return hits(q,p,mm)
def partner(files,wl,wr,mm=2,lo=700,hi=3200):
    out=[]
    for f in files:
        a=os.path.basename(f)[:15]
        for ct,s in fna(f).items():
            if len(s)<lo: continue
            ends_f=[(int(i),k) for k,p in (('L',wl),('R',wr)) for i in hits(s,p,mm)]
            ends_r=[(int(i)+len(p),k) for k,p in (('L',wl),('R',wr)) for i in hits(s,rc(p),mm)]
            for x,k1 in ends_f:
                for y,k2 in ends_r:
                    if lo<y-x<hi:
                        o_=longorf(s[x:y])[0]
                        if len(o_)>=180: out.append((a,ct,x,y,y-x,tsdlen(s,x,y),s[x-9:x],s[x:x+20],rc(s[y-20:y]),s[y:y+9],o_))
    return pd.DataFrame(out,columns='asm ct x y len tsd fl le re fr orf'.split())
leads={'Nostoc8173':(8173,'GGGAGCAATGCGATTT','GGGAGCGATGCGATTT'),'Nostoc5623':(5623,'GGGAGCAATGCGATTT','GGGAGCAACGCGATTT'),'Nodularia1995':(1995,'GGGAGCAACGCGATTT','GGGAGCGATGCGAAAA'),
 'Waterburya8330':(8330,'TAGGGCTGTTTCATTC','TAGGGCTGTTTCATTC'),'Waterburya8332':(8332,'CAATACCGTTCGGTTA','CAATACTGTTCGGTCA'),'Geminocystis4939':(4939,'GGCTCTTCTACAGTAG','GGTTCTTCTACTTTGA'),
 'Rubripirellula6484':(6484,'ATTGCAAAATGAAC','ATTGCAAATTGAAC'),'Daejeonia1149':(1149,'CCTTGACAAGGGTG','CCTTGGCAAGGGTA')}
PT={}
for k,(g,wl,wr) in leads.items():
    p=partner([f'{STR_WORK}/mobility/fna/{Z.asm[g]}.fna.gz'],wl,wr); PT[k]=p; print('##',k,Z.asm[g],Z.genus[g],len(p)); 
    for r in p.head(6).itertuples(): print('   ',r.ct,r.x,r.len,r.tsd,r.fl,r.le,r.re,r.fr,len(r.orf),r.orf[:60])

# ---- step 35
cyf=[l.strip() for l in open(W+'cyfiles.txt')]
names_=dict(zip(A.acc,A.organism_name+' '+A.infraspecific_name.astype(str)))
def filt(p,lo=900): 
    return p[(p.tsd>=4)].drop_duplicates(['asm','ct','x','y'])
from joblib import Parallel,delayed
def show(p,n=14):
    for r in p.sort_values('tsd',ascending=False).drop_duplicates('orf').head(n).itertuples(): print('   ',names_.get(r.asm,r.asm)[:45],r.asm,r.x,r.len,r.tsd,r.fl,r.le,r.re,r.fr,len(r.orf))
# fast: only genomes with exact 12-mer cores of both ends
def quick(files,wl,wr,mm):
    cl,cr=wl[:12],wr[:12]; out=[]
    for f in files:
        s=gzip.open(f,'rt').read().upper().replace('\n','')
        if any(c in s for c in (wl[:10],rc(wl[:10]))) and any(c in s for c in (wr[:10],rc(wr[:10]))): out.append(f)
    return partner(out,wl,wr,mm)
t0=time.time()
for k in ('Waterburya8330','Waterburya8332','Geminocystis4939'):
    g,wl,wr=leads[k]; p=quick(cyf,wl,wr,3); PT[k+'_cy']=p; f_=filt(p); print('##',k,len(p),len(f_),round(time.time()-t0)); show(f_)

# ---- step 36
try:
    sg=R_[(R_.same>=1)].copy()
    def showgrp(asm,prot,mx=12):
        d=sg[(sg.asm==asm)&(sg.prot==prot)]
        # align on one reference: use the pairwise alignments to the locus with most partners
        ref=d.sort_values('same',ascending=False).iloc[0]; print('##',prot,ref.genus,asm,len(d),'ref len',ref.len)
        q=k[(k.qi==ref.g)&(Z.asm.values[k.si]==asm)].sort_values('len',ascending=False).drop_duplicates('si')
        s=S[ref.g]; print('  L',s[ref.x-34:ref.x].lower()+s[ref.x:ref.x+30],'  R',s[ref.y-30:ref.y]+s[ref.y:ref.y+34].lower())
        for r in q.head(mx).itertuples():
            t=S[r.si]; 
            if r.st=='plus': Lp=t[max(0,r.x2-(r.x-(ref.x))-34):][:64]; Rp=t[r.y2+(ref.y-r.y)-30:][:64]
            else:
                t=rc(t); n=len(t); x2=n-r.y2; y2=n-r.x2; Lp=t[max(0,x2-(r.x-ref.x)-34):][:64]; Rp=t[y2+(ref.y-r.y)-30:][:64]
            f=lambda p,q_:''.join('.' if a==b else a.lower() for a,b in zip(p,q_))
            print('   ',f(Lp,s[ref.x-34:ref.x+30]),'    ',f(Rp,s[ref.y-30:ref.y+34]),r.id,r.x-ref.x,r.y-ref.y)
    for a_c,p_ in sg.groupby(['asm','prot']).size().sort_values(ascending=False).head(16).index: showgrp(a_c,p_,7)
except Exception:
    __import__("builtins").print("cell 163 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 37
ru=pd.read_excel(W+'Tables_insertion_polymorphism.xlsx',sheet_name='Runs'); print(ru[ru.species.str.contains('aponinum')].to_string())
fl=FL[(FL.len.between(1000,1300))&(FL.ol>330)].copy()
t7=[t if len(t)==7 else '' for t in fl.tsd]; print(len(fl),collections.Counter(fl.tsd.str.len())); t7=[t for t in t7 if t]
print(pd.DataFrame([list(a) for a in t7]).apply(lambda c:c.value_counts(normalize=True)).fillna(0).round(2).to_string())

# ---- step 38
z8=lambda g,x0,y0:S[g][x0:y0]
for g in (8330,8332):
    r=Z.iloc[g]; print(g,r.ctg,r.s,r.e,r.pu,'|',r.pd,r.gu,r.gd,r.es,r.ee); print(S[g][r.es-160:r.es].lower()+S[g][r.es:r.ee]+S[g][r.ee:r.ee+110].lower())
for g in (5623,5624,8173,1995,4939): r=Z.iloc[g]; print(g,r.genus,r.pu,'|',r.pd,r.prot); print(S[g][r.es-20:r.es].lower()+S[g][r.es:r.ee]+S[g][r.ee:r.ee+20].lower())

# ---- step 40
try:
    k=m[m.near]
except Exception:
    __import__("builtins").print("cell 167 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 41
tips={'ISAba11 group':('CTGACGTTACGCAC','CTGATGTTACGCAA'),'ISLre2':('GGGAGCAATGCGAT','GGGAGCAACGCGAT'),'ISAs1':('TAGGGCTGTTTCAT','TAGGGCTGTTTCAT'),'ISL3':('GGCTCTTCTACAGT','GGTTCTTCTACTTT')}
def scanone(l,r,lim=5):
    q,_=runscan(list(Z.seq),list(Z.a),list(Z.b),[l],[r],lim=lim); return pd.DataFrame(q,columns='g t d x y sw'.split())
SC={}
for n,(l,r) in tips.items():
    q=scanone(l,r); q0=scanone(l[::-1],r[::-1]); q['prot']=Z.fam2.values[q.g];q['genus']=Z.genus.values[q.g];q['ph']=Z.phylum.values[q.g]; q['tl']=[tsdlen(S[g],x,y) for g,x,y in zip(q.g,q.x,q.y)]; q0['tl']=[tsdlen(S[g],x,y) for g,x,y in zip(q0.g,q0.x,q0.y)]
    SC[n]=q; print('##',n,'d<=5',len(q),'null',len(q0),'d<=4',(q.d<=4).sum(),(q0.d<=4).sum(),'| with TSD>=6',(q.tl>=6).sum(),(q0.tl>=6).sum()); print(q[q.d<=5].groupby(['prot','ph','genus']).agg(n=('g','size'),d=('d','min'),tsd=('tl','max')).sort_values('d').head(12).to_string())
print('cyano TIGR02436 loci',((Z.phylum.str.startswith('Cyano'))&(Z.fam2=='TIGR02436')).sum())

# ---- step 42
mm_=zz[E1(zz.qi.values,zz.x.values,zz.y.values)&E1(zz.si.values,zz.x2.values,zz.y2.values)&(zz.id>=88)].copy()
mm_['near']=[(x>=a_[i]-Z.gu.values[i]-60)&(y<=b_[i]+Z.gd.values[i]+60) for i,x,y in zip(mm_.qi,mm_.x,mm_.y)]; k=mm_[mm_.near]
for n in ('ISAba11 group','ISAs1'):
    for r in SC[n][~SC[n].genus.isin(['PCC-10605'])].itertuples():
        zr=Z.iloc[r.g]; print(n,r.g,r.prot,r.genus,zr.asm,zr.pu,'|',zr.pd,'d',r.d,'tsd',r.tl,'len',r.y-r.x,S[r.g][r.x-12:r.x].lower()+S[r.g][r.x:r.x+24],rc(S[r.g][r.y-24:r.y]),S[r.g][r.y:r.y+12].lower(),'arm offs',r.x-zr.es,r.y-zr.ee)
for a_c,p_ in sg.groupby(['asm','prot']).size().sort_values(ascending=False).head(14).index: showgrp(a_c,p_,5)

# ---- step 43
d=sg[(sg.asm=='GCF_030295425.1')]; ref=d.sort_values('same',ascending=False).iloc[0]; el_=S[ref.g][ref.x:ref.y]; print(el_)
gm=fna(STR_WORK+'/mobility/fna/GCF_030295425.1.fna.gz'); gid_=gi['GCF_030295425.1']; Xg=Gn[st_[gid_]:st_[gid_+1]]
open(W+'me.fa','w').write('>e\n'+el_+'\n'); open(W+'mg.fa','w').write(''.join(f'>{c}\n{s}\n' for c,s in gm.items()))
r=sh(f"cd {W}; blastn -query me.fa -subject mg.fa -word_size 11 -evalue 1e-3 -dust no -outfmt '6 qstart qend sstart send pident sseqid'"); L_=[l.split() for l in r.stdout.splitlines()]; print(len(L_))
cn=list(gm)
def nb(c,p,q):
    i=cn.index(c); h=Xg[(Xg[:,1]==i)&(Xg[:,3]>p-900)&(Xg[:,2]<q+900)]; return [str(pl[t[5]])[:38] for t in h]
for l in sorted(L_,key=lambda l:int(l[2])):
    s0,s1=int(l[2]),int(l[3]); p,q=min(s0,s1)-1,max(s0,s1); s=gm[l[5]]; w=s[p-14:q+14]; w=w if s0<s1 else rc(w); print(l[0],l[1],l[4],p,'+' if s0<s1 else '-',w[:14].lower()+w[14:26],w[-26:-14]+w[-14:].lower(),nb(l[5],p,q))
print(collections.Counter(str(pl[t]) for t in Xg[:,5] if tpi[t]).most_common(20))
print([str(pl[t]) for t in Xg[:,5] if re.search('integrase|recombin|reverse|matur|resolv|Rpn|transpos|TnpB',str(pl[t]))][:60])

# ---- step 44
full=[l for l in L_ if int(l[0])==1 and int(l[1])>=577]
seqs=[]
for l in full:
    s0,s1=int(l[2]),int(l[3]); s=gm[l[5]]; p,q=min(s0,s1)-1,max(s0,s1); w=s[max(0,p-2500):q+600] if s0<s1 else rc(s[max(0,p-600):q+2500]); seqs.append((p,w))
print(len(seqs)); w0=seqs[-1][1]
# common left boundary: compare each to the reference backwards from element start
def back(u,v,i=2500):
    n=0;mis=0
    while i-n-1>=0 and mis<=max(3,n*.05): 
        n+=1; mis+=u[i-n]!=v[i-n]
        if mis>max(3,n*.05): break
    return n
for p,w in seqs: print(p,back(w,w0),end=' | ')
print()
import itertools
bk=collections.Counter(back(a_1[1],b_1[1]) for a_1,b_1 in itertools.combinations(seqs,2)); print(bk.most_common(8))
n=bk.most_common(1)[0][0]
for p,w in seqs: 
    for n_ in [n]: print(p,w[2500-n_-10:2500-n_+34],'...',rc(w[2500+579-30:2500+579+12]))

# ---- step 45
try:
    for p,w in seqs:
        i=[m_.start() for m_ in re.finditer('CTAGG[GC]TGTGT[TA]',w)]
        j=[m_.end() for m_ in re.finditer('A[AC]ACA[GC][AC]C[CT]TAG',w)]
        print(p,len(w),[2500-x for x in i][:5],[x-2500 for x in j][:4])
        if i and j: 
            x=i[0]; y=[q for q in j if q>2900]; 
            if y: y=y[0]; print('     ',w[x-8:x].lower()+w[x:x+26],rc(w[y-26:y]),w[y:y+8].lower(),y-x,'tsd',max((n for n in range(2,9) if w[x-n:x]==w[y:y+n]),default=0))
except Exception:
    __import__("builtins").print("cell 172 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 46
code='''
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')
import gzip,glob,collections,re,numpy as np,pandas as pd,pickle,os,sys,subprocess,time,ctypes,itertools
from Bio.Seq import Seq
W=STR_WORK+'/mobility/mob/'
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
sh=lambda c:subprocess.run(c,shell=True,capture_output=True,text=True)
def fna(p):
    d={}
    for x in gzip.open(p,'rt').read().split('>')[1:]:
        h,s=x.split('\\n',1); d[h.split()[0]]=s.replace('\\n','').upper()
    return d
def hits(q,p,mm):
    x=np.frombuffer(q.encode(),np.uint8); n=len(q)-len(p)+1; s=np.zeros(max(n,0),np.int16)
    for i,c in enumerate(p.encode()): s+=x[i:n+i]!=c
    return np.flatnonzero(s<=mm)
def longorf(s):
    b=('',0,0)
    for st,q in ((1,s),(-1,rc(s))):
        for f in range(3):
            t=q[f:]; t=t[:len(t)//3*3]; pos=0
            for p in str(Seq(t).translate(table=11)).split('*'):
                k=re.search('[MVL]',p)
                if k and len(p)-k.start()>len(b[0]):
                    a=f+3*(pos+k.start()); e=f+3*(pos+len(p)); b=('M'+p[k.start()+1:],st,(a,e) if st==1 else (len(s)-e,len(s)-a))
                pos+=len(p)+1
    return b
def endscore(p,q,k=16):
    w=np.linspace(1.4,.6,k); best=-9
    for d in (0,1,-1):
        P,Q=(p[1:],q) if d==1 else (p,q[1:]) if d==-1 else (p,q)
        n=min(k,len(P),len(Q)); m=sum(w[i]*(1 if P[i]==Q[i] else -.6) for i in range(n))-(1 if d else 0); best=max(best,m)
    return best
IS={}
for x in open(W+'isf/IS.fna').read().split('>')[1:]:
    h,s=x.split('\\n',1); IS[h.split()[0]]=s.replace('\\n','').upper()
IC=pd.read_csv(W+'isf/IS.csv').drop_duplicates('Name').set_index('Name')
def scan(a,b,top=8):
    res=sorted(((max(endscore(a,s[:20])+endscore(b,rc(s[-20:])),endscore(a,rc(s[-20:]))+endscore(b,s[:20])),n) for n,s in IS.items()),reverse=True)
    return [(round(x,1),n,IS[n][:20],rc(IS[n][-20:]),IC.DR.get(n.split('_')[0]),IC.Origin.get(n.split('_')[0])) for x,n in res[:top]]
def tsdlen(s,x,y,lo=4,hi=13): return max((n for n in range(lo,hi+1) if x>=n and s[x-n:x]==s[y:y+n]),default=0)
def genesof(acc):
    z=np.load(STR_WORK+'/mobility/work/.cache/ncbi/genes.npz',allow_pickle=True); return z
'''
W=STR_WORK+'/mobility/mob/'; import os,sys
open((STR_WORK+'/mobility/scripts')+'/moblib.py','w').write(code); sys.path.insert(0,STR_WORK+'/mobility/scripts')
from moblib import *
# keep the annotation of the panel genomes with our loci only, in a small file
z=np.load(STR_WORK+'/mobility/work/.cache/ncbi/genes.npz',allow_pickle=True); G_=z['G'].astype(np.int32); pl=z['pl']; pn=z['panel']
LX=pd.read_pickle(STR_WORK+'/mobility/LX.pkl'); keep=set(LX.asm); gi={a:i for i,a in enumerate(pn)}
kp=np.isin(G_[:,0],[gi[a] for a in keep if a in gi]); g2=G_[kp]; np.savez(W+'gsub.npz',G=g2,pl=pl,pn=pn); print(g2.shape)
Z=LX[LX.fam2.isin(['TIGR02436','GxxExxY','DUF559','Avd'])].reset_index(drop=True); Z.to_pickle(W+'Z.pkl'); print(len(Z))
del G_,LX,z,kp; import gc; gc.collect()

# ---- step 47
gm=fna(STR_WORK+'/mobility/fna/GCF_030295425.1.fna.gz'); Zm=Z[(Z.asm=='GCF_030295425.1')&(Z.fam2=='GxxExxY')]; print(len(Zm))
CO=[]
for r in Zm.itertuples():
    s=gm[r.ctg]; w=s[max(0,r.s-2500):r.e+2500]; 
    if r.st in ('-',-1,0) : w=rc(w)
    # orient so that the element's right end (AACACACCCTAG) lies after the gene
    if not re.search('A[AC]ACA[GC][AC]C[CT][TA]?[AT]?G?',w[2500:]): w=rc(w)
    i=[m_.start() for m_ in re.finditer('C[TC]A[GA]G[GC]TGTGT[TA]C',w) if m_.start()<2700]; j=[m_.end() for m_ in re.finditer('G[AT]ACACA[GC][AC]C[CT][TA][AG]G',w) if m_.end()>2500]
    if i and j:
        x,y=i[-1],j[0]; CO.append((r.s,y-x,tsdlen(w,x,y,2),w[x-8:x],w[x:x+24],rc(w[y-24:y]),w[y:y+8],w[x:y]))
    else: print(r.s,'incomplete',len(i),len(j))
CO=pd.DataFrame(CO,columns='s len tsd fl le re fr seq'.split()); print(CO.drop(columns='seq').to_string())
b=CO.loc[CO.seq.map(lambda q:len(longorf(q)[0])).idxmax()]; o1=longorf(b.seq); print(b.len,o1[2],len(o1[0]),o1[0])
open(W+'q1.faa','w').write('>x\n'+o1[0]+'\n'); print(sh(f"cd {W}; rpsblast -query q1.faa -db {STR_WORK}/mobility/cdd/Pfam -evalue 0.01 -outfmt '6 stitle evalue qstart qend' | cut -c1-120").stdout)
[print(x) for x in scan(b.seq[:20],rc(b.seq[-20:]))]

# ---- step 48
st_=np.searchsorted(g2[:,0],np.arange(len(pn)+1))
is_t=np.array([bool(re.search(r'transpos|IS\d+ family|ISL3|ISAs1|ISNCY|ISKra4|ISLre2|ISAzo13|insertion element',str(p))) and not re.search('RNA-guided|TnpB|Rpn|regulator|resolvase|helper|conjugative|accessory',str(p)) for p in pl])
other=np.array([bool(re.search(r'integrase|recombinase|invertase',str(p))) and not re.search('RecA|XerC|XerD|DDE|transpos|homologous',str(p)) for p in pl])
rtp=np.array([bool(re.search(r'reverse transcriptase|RNA-directed DNA pol|maturase',str(p))) and not re.search('hydrogenase|protein maturase|nickel|radical',str(p)) for p in pl])
# neighbours of each locus and of random genes of similar length in the same genomes
ctgs={}
def names_of(a):
    if a not in ctgs: ctgs[a]=[l[1:].split()[0] for l in gzip.open(f'{STR_WORK}/mobility/fna/{a}.fna.gz','rt') if l[0]=='>']
    return ctgs[a]
rng=np.random.default_rng(0); rows=[];ctrl=[]
for a,d in Z.groupby('asm'):
    X=g2[st_[gi[a]]:st_[gi[a]+1]]; nn=names_of(a); own=[]
    def nei(i):
        out=[]
        for j in (i-1,i+1):
            if 0<=j<len(X) and X[j,1]==X[i,1]:
                gap=(X[i,2]-X[j,3]) if j<i else (X[j,2]-X[i,3]); out.append((int(X[j,5]),int(gap),int(j)))
        return out
    for r in d.itertuples():
        k=nn.index(r.ctg); h=np.flatnonzero((X[:,1]==k)&(X[:,2]<r.e)&(X[:,3]>r.s))
        if not len(h): continue
        i=h[np.argmin(np.abs(X[h,2]-r.s))]; own.append(i); rows.append((r.Index,r.fam2,r.genus,r.phylum,a,i,nei(i)))
    L=X[:,3]-X[:,2]; c=np.flatnonzero((L>270)&(L<600)); c=np.setdiff1d(c,own)
    for i in rng.choice(c,min(len(c),3*len(d)),replace=False): ctrl.append(('control','',a,i,nei(i)))
def fr(v,mask): return np.mean([any(mask[p] and g<700 for p,g,_ in x) for x in v])
NR=pd.DataFrame(rows,columns='g prot genus phylum asm i nb'.split())
for p in ('TIGR02436','GxxExxY','DUF559','Avd'):
    v=NR[NR.prot==p]; ca=[c[4] for c in ctrl if c[2] in set(v.asm)]
    print(p,len(v),'transposase next door',round(fr(v.nb,is_t),4),'control',round(fr(ca,is_t),4),'| integrase/recombinase',round(fr(v.nb,other),4),round(fr(ca,other),4),'| RT',round(fr(v.nb,rtp),4),round(fr(ca,rtp),4))

# ---- step 49
import subprocess,os,re
W=STR_WORK+'/mobility/mob/'; d=W+'rd'
sh=lambda c:subprocess.run(c,shell=True,capture_output=True,text=True)
for acc,strain,lr in [('SRR32806074','ZR-7',1),('SRR31936212','ZR-1',1),('SRR31936220','ZR-2',1),('SRR31936234','ZR-3',0)]:
    if acc!='SRR32806074': sh(f'cd {d}; curl -sf --retry 4 -o x.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}; fastq-dump --fasta 0 -X {60000 if lr else 1000000} --split-spot --skip-technical -Z ./x.sra > x.fa; rm x.sra')
    # about 40-fold coverage of the 4.3 Mb genome
    n=0
    with open(d+'/y.fa','w') as f:
        keep=False
        for l in open(d+'/x.fa'):
            if l[0]=='>':
                if n>1.8e8: break
                f.write(l)
            else: f.write(l); n+=len(l)
    os.remove(d+'/x.fa')
    o='-F 15 --range-culling -k 5' if lr else '-k 1'
    r=sh(f"cd {d}; diamond blastx -q y.fa -d tnpdb {o} -e 1e-4 -p 2 --sensitive -b 0.3 -f 6 qseqid sseqid pident length qstart qend sstart send evalue qlen > {acc}.tsv; cut -f1 {acc}.tsv | sort -u > ids; wc -l < ids; sort -k4,4nr {acc}.tsv | head -6; seqtk subseq y.fa ids > {acc}.hit.fa"); print(strain,acc,'bases',n,r.stdout,r.stderr[-200:] if 'rror' in r.stderr else '',flush=True)
    os.remove(d+'/y.fa')

# ---- step 50
NR.to_pickle(W+'NR.pkl')
# composite units: insertion gene + neighbouring transposase gene, found again elsewhere in the same genome with both genes
CU=[]; todo=collections.defaultdict(list)
for r in NR.itertuples():
    for p,g_,j in r.nb:
        if (is_t[p] or other[p] or rtp[p]) and g_<700: todo[r.asm].append((r.g,r.i,j,p))
print('genomes',len(todo),'cases',sum(map(len,todo.values())))
os.makedirs(W+'tmpb',exist_ok=True)
for a,L in todo.items():
    gs=fna(f'{STR_WORK}/mobility/fna/{a}.fna.gz'); cn=list(gs); X=g2[st_[gi[a]]:st_[gi[a]+1]]
    with open(W+'tmpb/q.fa','w') as f:
        for n_,(g_,i,j,p) in enumerate(L):
            s=gs[cn[X[i,1]]]; lo=min(X[i,2],X[j,2]); hi=max(X[i,3],X[j,3]); f.write(f'>{n_}_{lo}_{hi}_{max(0,lo-800)}\n{s[max(0,lo-800):hi+800]}\n')
    with open(W+'tmpb/g.fa','w') as f: [f.write(f'>{k}\n{s}\n') for k,s in enumerate(gs.values())]
    o=sh(f"cd {W}tmpb; blastn -query q.fa -subject g.fa -word_size 28 -dust no -evalue 1e-30 -perc_identity 88 -outfmt '6 qseqid sseqid pident length qstart qend sstart send qlen'").stdout
    c=collections.defaultdict(list)
    for l in o.splitlines():
        q,s_,pi,ln,qs,qe,ss,se,ql=l.split('\t'); n_,lo,hi,q0=map(int,q.split('_')); x=q0+int(qs)-1; y=q0+int(qe); 
        own=int(s_)==X[L[n_][1],1] and abs(min(int(ss),int(se))-x)<50
        if own: continue
        if x<=lo+30 and y>=hi-30: c[n_].append((float(pi),x,y,int(s_),int(ss),int(se),int(qs)>15 and int(qe)<int(ql)-15))
    for n_,v in c.items():
        g_,i,j,p=L[n_]; v=[t for t in v if t[6]]
        if v:
            x=collections.Counter(t[1] for t in v).most_common(1)[0][0]; y=collections.Counter(t[2] for t in v).most_common(1)[0][0]
            CU.append((g_,Z.fam2[g_],Z.genus[g_],a,str(pl[p]),len(v),max(t[0] for t in v),y-x,cn[X[i,1]],x,y,gs[cn[X[i,1]]][x-10:x],gs[cn[X[i,1]]][x:x+24],rc(gs[cn[X[i,1]]][y-24:y]),gs[cn[X[i,1]]][y:y+10],tsdlen(gs[cn[X[i,1]]],x,y,2)))
CU=pd.DataFrame(CU,columns='g prot genus asm enz copies id len ctg x y fl le re fr tsd'.split()); CU.to_pickle(W+'CU.pkl')
print(len(CU)); print(CU.groupby(['prot','genus','asm','enz']).agg(n=('g','size'),copies=('copies','max'),id=('id','max'),len=('len','median'),le=('le','first'),re=('re','first'),tsd=('tsd','max')).sort_values('n',ascending=False).head(60).to_string())

# ---- step 51
b=NR[(NR.prot=='TIGR02436')]
def rtn(x): return [str(pl[p]) for p,g_,_ in x if rtp[p] and g_<700]
b=b.assign(rt=[rtn(x) for x in b.nb]); r=b[b.rt.map(len)>0]
print(len(r)); print(collections.Counter(q for x in r.rt for q in x).most_common(8)); print(r.phylum.value_counts().head(10)); print(r.genus.value_counts().head(12))
# is the locus's own gene annotated as Avd-like, and where are the loci relative to DGR
own=[]
for x in r.itertuples():
    X=g2[st_[gi[x.asm]]:st_[gi[x.asm]+1]]; own.append(str(pl[X[x.i,5]]))
print(collections.Counter(own).most_common(8)); print(Z.columns.tolist()); 
print(collections.Counter(str(pl[p]) for x in r.nb for p,_,_ in x).most_common(12))

# ---- step 52
def copies(a,ctg,x,y,ni=95):
    gs=fna(f'{STR_WORK}/mobility/fna/{a}.fna.gz'); cn=list(gs); u=gs[ctg][x:y]
    open(W+'tmpb/q.fa','w').write('>u\n'+u+'\n')
    with open(W+'tmpb/g.fa','w') as f: [f.write(f'>{k}\n{s}\n') for k,s in enumerate(gs.values())]
    o=sh(f"cd {W}tmpb; blastn -query q.fa -subject g.fa -word_size 16 -dust no -evalue 1e-10 -max_hsps 500 -outfmt '6 sseqid pident length qstart qend sstart send'").stdout
    H=[l.split('\t') for l in o.splitlines()]; H=[(int(h[0]),float(h[1]),*map(int,h[2:])) for h in H]; L=len(u); out=[]
    # pair left-end and right-end hits on the same strand
    le=[h for h in H if h[3]<=6]; re_=[h for h in H if h[4]>=L-5]
    for h in le:
        plus=h[6]>h[5]; best=None
        for k in re_:
            if k[0]!=h[0] or (k[6]>k[5])!=plus: continue
            A=h[5]-h[3]+1 if plus else h[5]+h[3]-1; B=k[6]+(L-k[4]) if plus else k[6]-(L-k[4]); sp=(B-A+1) if plus else (A-B+1)
            if 60<sp<L+2500 and (best is None or sp<best[2]): best=(A,B,sp)
        if best:
            A,B,sp=best; s=gs[cn[h[0]]]; lo,hi=(A-1,B) if plus else (B-1,A)
            ff=s[max(0,lo-14):lo]; fr_=s[hi:hi+14]
            if not plus: ff,fr_=rc(fr_),rc(ff)
            out.append((cn[h[0]],lo,hi,'+' if plus else '-',sp,h[1],ff,fr_))
    return u,sorted(set(out),key=lambda t:-t[4]),gs,cn
def genes(a,cn,ctg,lo,hi):
    X=g2[st_[gi[a]]:st_[gi[a]+1]]; k=cn.index(ctg); h=np.flatnonzero((X[:,1]==k)&(X[:,2]>=lo-60)&(X[:,3]<=hi+60)); return [(int(X[i,2]-lo),int(X[i,3]-lo),int(X[i,4]),str(pl[X[i,5]])[:42],int(X[i,6])) for i in h]
GR={}
for nm,a,enz in [('Trichormus','GCF_000316645.1','ISL3'),('Nostoc','GCF_043099735.1','ISL3'),('MesoIS5','GCF_030295425.1','IS5'),('MesoIS630','GCF_030846775.1','IS630')]:
    c=CU[(CU.asm==a)&CU.enz.str.contains(enz)]; c=c[c.len==c.len.mode()[0]] if len(c.len.mode()) else c
    r=c.iloc[0]; u,cs,gs,cn=copies(a,r.ctg,r.x,r.y); GR[nm]=(u,cs)
    print('\n##',nm,a,Z.genus[r.g],'unit',r.ctg,r.x,r.y,len(u),'copies',len(cs)); print(u[:45],'|',rc(u)[:45]); print(genes(a,cn,r.ctg,r.x,r.y))
    for t in cs[:26]: print(t, 'genes', [g_[3][:22] for g_ in genes(a,cn,t[0],t[1],t[2])])

# ---- step 53
code='''
import re,os
from moblib import *
E='GGTTCTTGGCAACTTTTGG'
def ok(w): return len(w)==19 and sum(a!=b for a,b in zip(w,E))<=4
def f(p):
    d=fna(p); out=[]
    for c,s in d.items():
        a=[m.start() for m in re.finditer('(?=GGTTCTT|GGCTCTT)',s) if ok(s[m.start():m.start()+19])]
        b=[m.start()+7 for m in re.finditer('(?=AAGAACC|AAGAGCC)',s) if ok(rc(s[max(0,m.start()-12):m.start()+7]))]
        for x in a:
            y=[y for y in b if x+60<y<x+5000]
            if y:
                y=y[0]; t=max((n for n in range(6,10) if s[x-n:x]==s[y:y+n]),default=0)
                near=[n for n in (8,) if sum(i!=j for i,j in zip(s[x-8:x],s[y:y+8]))<=1]
                out.append((c,x,y,y-x,t,bool(near),s[x-8:x],s[y:y+8],s[x:y] if y-x<4000 else ''))
    return os.path.basename(p)[:15],out
'''
CW=STR_WORK+'/mobility/scripts'; open(CW+'/isl3scan.py','w').write(code)
import importlib,isl3scan; importlib.reload(isl3scan)
from multiprocessing import Pool
cy=[l.strip() for l in open(W+'cyfiles.txt')]; fs=sorted(set(cy)|set(f'{STR_WORK}/mobility/fna/{a}.fna.gz' for a in Z.asm.unique()))
t=time.time()
with Pool(3) as p: R3=p.map(isl3scan.f,fs,chunksize=10)
L3=pd.DataFrame([(a,*o) for a,v in R3 for o in v],columns='asm ctg x y len tsd near fl fr seq'.split()); L3=L3.drop_duplicates(['asm','ctg','x']); L3.to_pickle(W+'L3.pkl')
print(time.time()-t,len(fs),len(L3),L3.asm.nunique(),'TSD>=7',(L3.tsd>=7).sum()); print(np.histogram(L3.len,bins=[0,150,300,500,700,1000,1300,1700,2100,2400,2700,3500,5000]))
print(L3[L3.tsd>=7].groupby('asm').len.agg(['size','median','min','max']).sort_values('size',ascending=False).head(30))

# ---- step 54
print(sh('ls '+STR_WORK+'/mobility/hmm | head -30; which hmmsearch').stdout)
nmcy={}
for a in L3.asm.unique():
    p=next((q for q in cy if a in q),f'{STR_WORK}/mobility/fna/{a}.fna.gz'); nmcy[a]=gzip.open(p,'rt').readline().split(' ',1)[1][:45].strip()
L3['org']=L3.asm.map(nmcy)
def orfs(s,mn=70):
    o=[]
    for st,q in ((1,s),(-1,rc(s))):
        for fr in range(3):
            t=q[fr:]; t=t[:len(t)//3*3]; pos=0
            for p in str(Seq(t).translate(table=11)).split('*'):
                k=re.search('[MVL]',p)
                if k and len(p)-k.start()>=mn: o.append(('M'+p[k.start()+1:],st,fr+3*(pos+k.start())))
                pos+=len(p)+1
    return o
E3=L3[(L3.len>=60)&(L3.seq!='')].reset_index(drop=True)
with open(W+'tmpb/e.faa','w') as f:
    for i,s in enumerate(E3.seq):
        for j,(p,st,pos) in enumerate(orfs(s,60)): f.write(f'>{i}_{j}_{pos}_{st}_{len(p)}\n{p}\n')
hm=sh('find '+STR_WORK+'/mobility -iname "*02436*" | head; find '+STR_WORK+'/mobility -iname "*.hmm" | head -20').stdout; print(hm)

# ---- step 55
sh(f"cd {W}tmpb; hmmsearch --cut_nc --tblout h1.txt -o /dev/null {STR_WORK}/mobility/hmm/TIGR02436.1.HMM e.faa; hmmsearch -E 1e-3 --tblout h2.txt -o /dev/null {STR_WORK}/mobility/hmm/TIGR02436.1.HMM e.faa")
t0=orfs(GR['Trichormus'][0],300)[0][0]; print('Trichormus transposase',len(t0),t0[:60])
open(W+'tmpb/t0.faa','w').write('>t0\n'+t0+'\n')
bl=sh(f"cd {W}tmpb; blastp -query t0.faa -subject e.faa -evalue 1e-8 -max_target_seqs 1000 -outfmt '6 sseqid pident length evalue'").stdout
tn=collections.defaultdict(int); tid={}
for l in bl.splitlines(): q=l.split('\t'); i=int(q[0].split('_')[0]); tn[i]+=int(q[2]); tid[i]=max(tid.get(i,0),float(q[1]))
ph={}
for fn_ in ('h2.txt','h1.txt'):
    for l in open(W+'tmpb/'+fn_):
        if l[0]!='#': q=l.split(); i=int(q[0].split('_')[0]); ph[i]=(fn_[1]=='1',float(q[4]),int(q[0].split('_')[4]),q[0])
E3['tnp']=[min(tn.get(i,0),len(t0)) for i in range(len(E3))]; E3['tid']=[tid.get(i) for i in range(len(E3))]
E3['pas']=[ph.get(i,(0,))[0] if i in ph else None for i in range(len(E3))]; E3['paslen']=[ph[i][2] if i in ph else 0 for i in range(len(E3))]
def ty(r):
    a=r.tnp>=300; b_=r.paslen>0
    return 'transposase + TIGR02436' if a and b_ else 'transposase only' if a else 'TIGR02436 only' if b_ else 'transposase fragment' if r.tnp>50 else 'neither'
E3['type']=E3.apply(ty,axis=1)
print(E3.groupby('type').agg(n=('x','size'),genomes=('asm','nunique'),tsd7=('tsd',lambda v:(v>=7).sum()),near=('near','sum'),med=('len','median'),mn=('len','min'),mx=('len','max')))
for k,d in E3.groupby('type'):
    print('\n',k); print(d.groupby(['org','asm']).agg(n=('x','size'),tsd=('tsd',lambda v:(v>=7).sum()),len=('len','median'),tid=('tid','max'),paslen=('paslen','max')).to_string())
E3.to_pickle(W+'E3.pkl')

# ---- step 56
# 1 passengers vs stand-alone copies
P=E3[E3.type=='transposase + TIGR02436']; seqs={l.split()[0][1:]:s for l,s in ((x.split('\n')[0],x.split('\n')[1]) for x in ['>'+y for y in open(W+'tmpb/e.faa').read().split('>')[1:]])}
print(Z.fam2.value_counts().to_dict())
zz=Z[(Z.fam2=='TIGR02436')]
with open(W+'tmpb/z.faa','w') as f:
    for i,r in zz.iterrows():
        p=longorf(r.seq)[0]
        if len(p)>80: f.write(f'>{i}\n{p}\n')
with open(W+'tmpb/p.faa','w') as f:
    for i in P.index: f.write(f'>{i}\n{seqs[ph[i][3]]}\n')
o=sh(f"cd {W}tmpb; blastp -query p.faa -subject z.faa -evalue 1e-5 -max_target_seqs 40 -outfmt '6 qseqid sseqid pident length evalue'").stdout
inside=set()
for r in zz[zz.asm.isin(P.asm)].itertuples():
    for e in P[P.asm==r.asm].itertuples():
        if r.ctg==e.ctg and r.s<e.y and r.e>e.x: inside.add(r.Index)
print('panel TIGR02436 loci inside complete ISL3 elements',len(inside),zz.loc[list(inside)].asm.value_counts().to_dict())
seen={}
for l in o.splitlines():
    q,s_,pi,ln,ev=l.split('\t')
    if int(s_) in inside: continue
    if q not in seen: seen[q]=(float(pi),int(ln),zz.genus[int(s_)],zz.asm[int(s_)],int(s_))
for q,v in seen.items(): print(P.org[int(q)][:35],v)
# 2 shuffled-end null for the ISAeme11 match
a_,b_='CTGACGTTACGCACTTATTG','CTGATGTTACGCAAAAAGAT'
obs=scan(a_,b_,3); print(obs)
rng=np.random.default_rng(1); import random; random.seed(1)
nu=[]
ends=[(s[:20],rc(s[-20:])) for s in IS.values() if len(s)>200]
def best(a,b): return max(max(endscore(a,x)+endscore(b,y),endscore(a,y)+endscore(b,x)) for x,y in ends)
for k in range(200):
    pm=random.sample(range(20),20); nu.append(best(''.join(a_[i] for i in pm),''.join(b_[i] for i in pm)))
print('null max of 200',max(nu),np.percentile(nu,[50,95]))

# ---- step 57
def aln(d):
    open(W+'tmpb/al.fa','w').write(''.join(f'>{k}\n{v}\n' for k,v in d.items())); o=sh(f'mafft --quiet --auto {W}tmpb/al.fa').stdout
    return {x.split('\n')[0]:''.join(x.split('\n')[1:]) for x in o.split('>')[1:]}
def acid(A,ref,mn=1.0):
    ks=list(A); L=len(A[ks[0]]); r=[];n=0
    for j in range(L):
        c=[A[k][j] for k in ks]; 
        if A[ref][j]!='-': n+=1
        for x in 'DEH':
            if c.count(x)>=mn*len(ks) : r.append(f'{x}{n}')
    return r
tq={x.split('\n')[0].split()[0]:''.join(x.split('\n')[1:]) for x in open(W+'tq.faa').read().split('>')[1:]}
g=fna(STR_WORK+'/mobility/fna/GCF_000332195.1.fna.gz') if os.path.exists(STR_WORK+'/mobility/fna/GCF_000332195.1.fna.gz') else fna(next(q for q in cy if 'GCF_000332195.1' in q))
s=g['NZ_KB235922.1'][3616594:3617688]; tq['Pleurocapsa']=longorf(s)[0]; print({k:len(v) for k,v in tq.items()})
A=aln(tq); print('ISAba11 group conserved acidic/His:',acid(A,'Pleurocapsa'))
print('identity to Pleurocapsa', {k:round(100*sum(a==b for a,b in zip(A[k],A['Pleurocapsa']) if a!='-' and b!='-')/max(1,sum(a!='-' and b!='-' for a,b in zip(A[k],A['Pleurocapsa']))),1) for k in A})
tr={f'{r.asm}_{i}':max((p for p,_,_ in orfs(r.seq,100)),key=len) for i,r in E3[E3.tnp>=300].iterrows()}
tr={k:v for k,v in tr.items() if len(v)>400}; tr=dict((v,k) for k,v in tr.items()); tr={k:v for v,k in tr.items()}
A=aln(tr); r0=next(k for k in tr if '316645' in k); print('ISL3',len(tr),sorted(len(v) for v in tr.values())); print(acid(A,r0,.95), len(tr[r0]))
isl3={n:max((p for p,_,_ in orfs(s,100)),key=len) for n,s in list(IS.items()) if 'ISL3' in n and len(s)>1000}
isl3=dict(list(isl3.items())[:40]); isl3['Nostoc']=tr[r0]; A=aln(isl3); print('vs ISfinder ISL3',acid(A,'Nostoc',.9))
# Mesoterricola
for nm in ('MesoIS5','MesoIS630'):
    cs=GR[nm][1]; a={'MesoIS5':'GCF_030295425.1','MesoIS630':'GCF_030846775.1'}[nm]; gs=fna(f'{STR_WORK}/mobility/fna/{a}.fna.gz'); res=[];seen=set();U=len(GR[nm][0])
    for c in cs:
        if (c[0],c[1]//50) in seen or c[4]>U*1.05 or c[4]<.95*U: continue
        seen.add((c[0],c[1]//50)); q=gs[c[0]][c[1]:c[2]]; q=q if c[3]=='+' else rc(q); L_=sorted(orfs(q,60),key=lambda t:-len(t[0])); res.append((q[:4],q[-4:],[len(p) for p,st,pos in L_ if st==1 and pos<850][:1],[len(p) for p,st,pos in L_ if st==1 and pos>850][:1],L_[0][0] if len(L_[0][0])>200 else ''))
    print(nm,len(res),collections.Counter((r[0],r[1]) for r in res)); print('tnp aa',collections.Counter(r[2][0] if r[2] else 0 for r in res)); print('passenger aa',collections.Counter(r[3][0] if r[3] else 0 for r in res))
    fam={n:max((p for p,_,_ in orfs(s,100)),key=len) for n,s in IS.items() if ('IS5_IS427' in n if nm=='MesoIS5' else 'IS630' in n) and len(s)>700}; fam=dict(list(fam.items())[:50]); m=collections.Counter(r[4] for r in res).most_common(1)[0][0]; m=max((r[4] for r in res),key=len); fam['M']=m; print(len(fam),len(m),m[:50]); print(acid(aln(fam),'M',.85))

# ---- step 58
open(W+'tmpb/pl.fa','w').write('>pl\n'+s+'\n'); open(W+'tmpb/io.faa','w').write('>io\n'+tq['GCF_004194535.1_Iodobacter']+'\n')
print(sh(f"cd {W}tmpb; blastx -query pl.fa -subject io.faa -evalue 1e-5 -seg no -outfmt '6 pident length qstart qend qframe sstart send evalue'").stdout)
for st,q in ((1,s),(-1,rc(s))):
    for f_ in range(3): 
        t=str(Seq(q[f_:][:len(q[f_:])//3*3]).translate(table=11)); 
        if max(map(len,t.split('*')))>90: print(st,f_,t)
# frameshift position in the alignment and any other copies in Pleurocapsa and other cyanobacteria
c7=pd.read_csv(W+'cy_tnp.tsv',sep='\t',header=None); print(c7.shape); print(c7.head(3).to_string()); 
# IS5 of Mesoterricola: frames
q=GR['MesoIS5'][0]; print([ (len(p),st,pos) for p,st,pos in orfs(q,60)]); print([ (len(p),st,pos) for p,st,pos in orfs(GR['MesoIS630'][0],60)][:6])
print(IC.loc[[n for n in ('ISAeme11','IS427','IS1650','ISLre2','ISAs1') if n in IC.index]].to_string())

# ---- step 59
c7.columns='q s pi ln qs qe ss se ev bit fr'.split(); c7['asm']=c7.s.str.split('|').str[0]; c7['ctg']=c7.s.str.split('|').str[1]
c7=c7[(c7.ln>=320)&(c7.pi>38)].copy(); c7['lo']=c7[['ss','se']].min(axis=1); c7['hi']=c7[['ss','se']].max(axis=1)
c7=c7.sort_values('bit',ascending=False); c7['bin']=(c7.lo+150)//600; keep=[];seen=set()
for r in c7.itertuples():
    k=(r.asm,r.ctg)
    if any(k==a and abs(r.lo-b)<400 for a,b in seen): continue
    seen.add((k,r.lo)); keep.append(r)
print(len(keep),'loci in',len({r.asm for r in keep}),'genomes')
A_='CTGACGTTACGCA'; res=[]
for a in {r.asm for r in keep}:
    g=fna(next(q for q in cy if a in q)); 
    for r in keep:
        if r.asm!=a: continue
        s_=g[r.ctg]; w=s_[max(0,r.lo-300):r.hi+300]; w0=max(0,r.lo-300); w=w if r.ss<r.se else rc(w)
        L_=w[:360]; R_x=rc(w)[:360]
        def be(v):
            h=[(sum(x!=y for x,y in zip(v[i:i+13],A_)),i) for i in range(len(v)-12)]; return min(h) if h else (99,0)
        l,ri=be(L_),be(R_x); x=l[1]; y=len(w)-ri[1]; p=longorf(w[x:y])[0]
        res.append((a,g and r.ctg,r.lo,r.hi,r.q[:22],r.pi,r.ln,l[0],ri[0],y-x,w[x:x+20],rc(w)[ri[1]:ri[1]+20],w[max(0,x-8):x],w[y:y+8],len(p)))
RC=pd.DataFrame(res,columns='asm ctg lo hi q pi ln dl dr len le re fl fr aa'.split())
RC['org']=[gzip.open(next(q for q in cy if a in q),'rt').readline().split(' ',1)[1][:32] for a in RC.asm]
print(RC.sort_values('dl').sort_values('aa',ascending=False)[['org','asm','ctg','lo','pi','ln','dl','dr','len','le','re','fl','fr','aa']].head(45).to_string()); print((RC.aa>=330).sum(), RC[RC.aa>=330].asm.nunique(), ((RC.aa>=330)&(RC.dl<=3)&(RC.dr<=3)).sum())

# ---- step 60
ap=pd.read_csv(W+'aponinum_copies_with_shared_ends.csv'); print(ap.shape,ap.columns.tolist()); print(ap.head(2).to_string())
D=pd.read_pickle(W+'D.pkl'); print(type(D), (D.shape,D.columns.tolist()) if hasattr(D,'columns') else ''); print(D.head(2).to_string()[:1500])
es=pd.read_pickle(W+'endscan.pkl'); ec=pd.read_pickle(W+'endscan_cy.pkl'); es['np']=es.pairs.str.len(); fl=[]
F=re.compile('CTGA[CT][CG]T?TACGCA'); R=re.compile('TGCGTAA?[CG][AG]TCAG')
for a in list(es[es.pairs.map(lambda v:any(950<x<1250 for x in v))].asm)+list(ec[ec.pairs.map(lambda v:any(950<x<1250 for x in v))].asm):
    p=f'{STR_WORK}/mobility/fna/{a}.fna.gz'; p=p if os.path.exists(p) else next(q for q in cy if a in q); nm_=gzip.open(p,'rt').readline().split(' ',1)[1][:40]
    for c,q in fna(p).items():
        e=[m.end() for m in R.finditer(q)]
        for m in F.finditer(q):
            y=[y for y in e if m.start()+950<y<m.start()+1250]
            if y: y=y[0]; x=m.start(); fl.append((a,nm_,c,x,y,y-x,q[x:x+20],rc(q[y-20:y]),tsdlen(q,x,y,5,9),q[x-7:x],q[y:y+7],len(longorf(q[x:y])[0])))
FL=pd.DataFrame(fl,columns='asm org ctg x y len le re tsd fl fr aa'.split()).drop_duplicates(['asm','ctg','x']); FL.to_pickle(W+'FL.pkl')
print(len(FL),FL.asm.nunique()); print(FL.groupby(['org','asm']).agg(n=('x','size'),len=('len','median'),intact=('aa',lambda v:(v>=340).sum()),tsd7=('tsd',lambda v:(v==7).sum()),tsd8=('tsd',lambda v:(v==8).sum())).to_string())

# ---- step 61
ap['key']=ap.left_flank.str[-15:]+ap.right_flank.str[:15]; ad=ap.drop_duplicates('key'); print('C. aponinum rows',len(ap),'distinct by flanks',len(ad),'direct repeat length',ad.direct_repeat.map(lambda v:len(v) if isinstance(v,str) else 0).value_counts().to_dict(), 'lengths',ad.length.describe()[['min','50%','max']].to_dict())
t1=[x for x in ad.direct_repeat if isinstance(x,str) and len(x)==7]
FX=FL[~FL.org.str.contains('aponinum')]; t2=[r.fl for r in FX.itertuples() if r.tsd==7]; print(len(t1),len(t2),'full-length',len(FX),'genomes',FX.asm.nunique(),'intact',(FX.aa>=340).sum())
def sym(T): 
    # target strand is arbitrary: count both strands
    B=T+[rc(x) for x in T]; return np.array([[sum(x[j]==b for x in B)/len(B) for b in 'ACGT'] for j in range(7)])
for T in (t1,t2): print(collections.Counter(T).most_common(5)); print(np.round(np.array([[sum(x[j]==b for x in T)/len(T) for b in 'ACGT'] for j in range(7)]).T,2))
k=E3[E3.type=='transposase + TIGR02436']; print('ISL3+TIGR',len(k),k.asm.nunique(),(k.tsd>=7).sum(),k.len.median())
s2=E3[(E3.type=='neither')&E3.org.str.contains('Nostoc')&E3.len.between(230,290)]; print('Nostoc short',len(s2),s2.asm.nunique(),(s2.tsd>=7).sum(),s2.len.median())
co=E3[(E3.type=='transposase only')&E3.asm.isin([a for a in E3.asm if any(a in q for q in cy)])]; print('cyano tnp only',len(co),co.asm.nunique(),co.len.median())
print('share both',set(k.asm)&set(s2.asm))
r=E3[(E3.asm=='GCF_000332075.2')&(E3.type=='transposase only')&(E3.tsd>=7)].iloc[0]; print(r.len,[(len(p),st,pos) for p,st,pos in orfs(r.seq,150)])
r=E3[(E3.asm=='GCF_000316645.1')&(E3.tsd>=7)&(E3.len==2317)].iloc[0]; print(r.len,[(len(p),st,pos) for p,st,pos in orfs(r.seq,100)],r.seq[:22],rc(r.seq)[:22])
r=s2[s2.tsd>=7].iloc[0]; print(r.org,r.asm,r.ctg,r.x,r.len,r.seq[:22],rc(r.seq)[:22],r.fl,r.fr)
ut=fna(glob.glob(W+'apo/*GCF_038630775.1*fna*')[0])['NZ_CP141255.1'][3458100:3458800]; print(len(ut),[m.start() for m in re.finditer('CTGACGTTACGCA|TGCGTAACGTCAG',ut)])
for r in (FL[FL.asm=='GCF_004194535.1'].iloc[0],FL[FL.asm=='GCF_050917435.1'].iloc[0]): print(r.org,r.len,r.le,r.re,r.fl,r.fr)
q=ad[(ad.length<700)].iloc[0]; print(q.strain,q.length,[(len(p),st,pos) for p,st,pos in orfs(q.sequence,80)])
