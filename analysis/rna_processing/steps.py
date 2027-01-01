# Steps of the analysis of RNA at TIGR02436 insertions, in the order they were run. See README.md.
# Steps that failed, ran in the shell or drew the figure are left out, so the numbers have gaps. The work folder is $STR_WORK/rna.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- step 1
import os, re, io, time, requests, pandas as pd, numpy as np, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa
from concurrent.futures import ThreadPoolExecutor
W=os.getcwd(); C=W+'/.cache'; os.makedirs(C,exist_ok=True); print(W,os.getcwd())
B='https://sra-pub-metadata-us-east-1.s3.amazonaws.com/'
keys=[(k,int(s)) for k,s in re.findall(r'<Key>([^<]*)</Key>.*?<Size>(\d+)',requests.get(B+'?list-type=2&prefix=sra/metadata/').text)]
class HF(io.RawIOBase):
    def __init__(s,u,n): s.u=u;s.n=n;s.p=0;s.S=requests.Session()
    def seekable(s):return True
    def readable(s):return True
    def tell(s):return s.p
    def seek(s,o,w=0):
        s.p=o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def read(s,k=-1):
        if k<0:k=s.n-s.p
        if k==0:return b''
        for a in range(5):
            try:
                r=s.S.get(s.u,headers={'Range':f'bytes={s.p}-{s.p+k-1}'},timeout=120);r.raise_for_status();b=r.content;break
            except Exception as e:
                if a==4: raise
                time.sleep(2)
        s.p+=len(b);return b
f=pq.ParquetFile(HF(B+keys[0][0],keys[0][1])); print(f.metadata.num_rows,f.metadata.num_row_groups); print(f.schema_arrow.names)
cp=pd.read_csv(STR_WORK+'/results/TIGR02436_copies.csv')
genera=sorted(cp.genus.dropna().unique()); print(len(genera),cp.assembly.nunique())

# ---- step 2
cols=['acc','assay_type','libraryselection','librarysource','librarylayout','platform','instrument','organism','sra_study','bioproject','mbytes','mbases','avgspotlen','library_name','sample_name','attributes','releasedate','center_name','experiment']
gs=set(genera)
def scan(ks):
    out=[];f=pq.ParquetFile(HF(B+ks[0],ks[1]))
    for g in range(f.metadata.num_row_groups):
        t=f.read_row_group(g,columns=['acc','assay_type','librarysource','organism'])
        d=t.to_pandas()
        gen=d.organism.fillna('').str.replace('[Candidatus','',regex=False).str.replace(r"[\[\]']",'',regex=True).str.split(' ').str[0]
        m=(gen.isin(gs)&d.librarysource.isin(['TRANSCRIPTOMIC','METATRANSCRIPTOMIC','OTHER','SYNTHETIC'])|gen.isin(gs)&d.assay_type.isin(['RNA-Seq','ssRNA-seq','RIP-Seq','ncRNA-Seq','miRNA-Seq','OTHER','FL-cDNA','Ribo-Seq','EST'])).values
        if m.any():
            t2=f.read_row_group(g,columns=cols).filter(pa.array(m)).to_pandas()
            t2['genus']=gen[m].values; out.append(t2)
    return pd.concat(out) if out else None
t0=time.time()
with ThreadPoolExecutor(4) as ex: R=pd.concat([r for r in ex.map(scan,keys) if r is not None])
R['attr']=R.attributes.map(lambda a:'; '.join(f"{x['k']}={x['v']}" for x in a) if a is not None else '')
R=R.drop(columns='attributes'); R.to_pickle(C+'/sra_rna.pkl')
print(time.time()-t0,len(R)); print(R.assay_type.value_counts().head(15))
print(R.groupby('organism').agg(n=('acc','size'),st=('bioproject','nunique')).sort_values('st',ascending=False).head(70).to_string())

# ---- step 4
R=pd.read_pickle(C+'/sra_rna.pkl')
txt=(R.library_name.fillna('')+' '+R.sample_name.fillna('')+' '+R.attr.fillna('')+' '+R.libraryselection.fillna('')).str.lower()
pat={'term':r"term-?seq|3'? ?end|3p-?seq|3pseq|rend-?seq|rend_seq|tagseq|rnatag|smrt-?cappable",'tex':r'\btex\b|tex\+|tex-|_tex|dRNA|drna-?seq|terminator|cappable|tss|primary transcript|5.?.?end|tap[+_-]','ribo':r'ribo-?seq|ribosome|footprint|\brpf|monosome|ribo_','deg':r'degradome|pare|rnase ?(iii|e|j|y|r)\b|\brnc\b|rne\b|5.?-?p-?seq'}
sp2=lambda o:' '.join(str(o).split(' ')[:2])
car=set(cp.organism.map(sp2)); R['sp']=R.organism.map(sp2); R['car']=R.sp.isin(car)
for k,p in pat.items():
    m=txt.str.contains(p,regex=True)&R.assay_type.isin(['RNA-Seq','OTHER','ssRNA-seq','ncRNA-Seq','miRNA-Seq','RIP-Seq'])
    R[k]=m
    x=R[m&R.car].groupby(['sp','bioproject']).agg(n=('acc','size'),mb=('mbases','median'),lay=('librarylayout','first'),ex=('library_name','first'),s=('sample_name','first')).reset_index()
    print('==',k,len(x)); print(x[~x.sp.str.contains('Pseudomonas|Vibrio|Clostrid|Acetivib')].to_string(max_colwidth=40))

# ---- step 5
R=R[R.assay_type.isin(['RNA-Seq','OTHER','ssRNA-seq','ncRNA-Seq','miRNA-Seq','RIP-Seq'])]
for b in ['PRJNA564991','PRJNA540869']: print(R[R.bioproject==b][['acc','organism','assay_type','librarylayout','mbases','avgspotlen','library_name','sample_name']].to_string())
def show(s,n=30):
    x=R[R.organism.str.contains(s,regex=True)&~R.organism.str.contains('metagenome')]
    x=x.groupby(['bioproject']).agg(org=('organism','first'),n=('acc','size'),mb=('mbases','median'),ln=('avgspotlen','median'),lay=('librarylayout','first'),ty=('assay_type','first'),sel=('libraryselection','first'),ex=('sample_name','first'),at=('attr',lambda a:a.iloc[0][:150]),d=('releasedate','max')).reset_index()
    print('\n==',s,len(x)); print(x.sort_values('n',ascending=False).head(n).drop(columns='d').to_string(max_colwidth=150))
show('Flavobacterium johnsoniae'); show('Prevotella ruminicola|Xylanibacter|melaninogenica|Hoylesella buccalis'); show('Elizabethkingia'); show('Nostoc punctiforme|Anabaena cyl'); show('Zobellia|Cytophaga hutch|Rhodopirellula|Salinibacter')
print(R[R.car].groupby('sp').bioproject.nunique().sort_values(ascending=False).head(120).to_string())

# ---- step 7
cp['sp']=cp.organism.map(sp2); cp['ok']=cp.same_strand_both&cp.hairpin
A=cp.groupby(['sp','assembly']).agg(organism=('organism','first'),phylum=('phylum','first'),n=('locus_tag','size'),same=('same_strand_both','sum'),ok=('ok','sum')).reset_index()
A=A[~A.sp.str.contains(r' sp\.$')]
pre={'GCF_000011065.1','GCF_000016645.1','GCF_002023665.2','GCF_000146165.2','GCF_000025925.1','GCF_013267595.1'}
RS=R[R.car&(R.platform=='ILLUMINA')&R.assay_type.isin(['RNA-Seq','ssRNA-seq'])&~txt.reindex(R.index).str.contains('ribo-?seq|footprint|metatranscript') if False else R.car&(R.platform=='ILLUMINA')&(R.assay_type.isin(['RNA-Seq','ssRNA-seq']))&(R.librarylayout=='PAIRED')&(R.avgspotlen>=140)&R.mbytes.between(100,1800)&(R.mbases>600)]
def norm(o): return re.sub(r'[^a-z0-9]','',str(o).lower())
sel=[]
for sp,g in A.groupby('sp'):
    r=RS[RS.sp==sp]
    if not len(r): continue
    # best assembly: strain named in the run organism, else most insertions
    best=None
    for _,a in g.iterrows():
        m=r[r.organism.map(norm)==norm(a.organism)] if len(a.organism.split())>2 else r.iloc[:0]
        k=(len(m)>0,a.assembly in pre,a.same)
        if best is None or k>best[0]: best=(k,a,m if len(m) else r)
    k,a,r=best
    r=r.copy(); r['d']=(r.mbytes-500).abs()
    pick=r.sort_values('d').drop_duplicates('bioproject').head(3)
    for _,x in pick.iterrows(): sel.append(dict(sp=sp,asm=a.assembly,asm_org=a.organism,phylum=a.phylum,n=a.n,same=a.same,ok=a.ok,run=x.acc,run_org=x.organism,bp=x.bioproject,mb=x.mbytes,mbases=x.mbases,ln=x.avgspotlen,exact=k[0]))
S=pd.DataFrame(sel); print(S.sp.nunique(),len(S),S.mb.sum()/1e3); u=S.drop_duplicates('sp'); print(u[['n','same','ok']].sum(),u.phylum.value_counts()); print(u.sort_values('ok',ascending=False)[['sp','n','same','ok','exact','run_org','mb']].head(60).to_string())
S.to_csv(C+'/breadth_runs.csv',index=False)

# ---- step 9
def soft(g):
    import gzip
    t=gzip.decompress(requests.get(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/soft/{g}_family.soft.gz',timeout=90).content).decode('utf8','replace'); o=[]
    for b in t.split('^SAMPLE = ')[1:]:
        o.append((b.split('\n')[0],re.search(r'!Sample_title = (.*)',b).group(1),(re.search(r'term=(SRX\d+)',b) or [0,''])[1],(re.search(r'!Sample_organism_ch1 = (.*)',b) or [0,''])[1]))
    return pd.DataFrame(o,columns=['gsm','title','srx','org'])
T=pd.concat([soft('GSE144492'),soft('GSE234958')]); T=T.merge(R[['acc','experiment','librarylayout','avgspotlen','mbases']],left_on='srx',right_on='experiment',how='left'); print(T.drop(columns='experiment').to_string()); T.to_csv(C+'/bt_geo.csv',index=False)
for b in ['PRJNA316931','PRJNA942264','PRJNA642850','PRJNA635152','PRJNA1256116','PRJNA339912']:
    x=R[R.bioproject==b]; print(b); print(x[['acc','organism','assay_type','librarylayout','mbases','avgspotlen','library_name','sample_name']].head(40).to_string())

# ---- step 12
g1=T[T.gsm.isin(T.gsm[:18])|T.title.str.contains('Pooled')]; print(g1[['title','acc','avgspotlen','mbases']].tail(6))
def w(n,rows): open(C+'/'+n,'w').write(''.join(' '.join(map(str,r))+'\n' for r in rows))
w('L_bt.txt',[('GCF_000011065.1',a,20000000,'SINGLE','polyA') for a in g1.acc]+[('GCF_000011065.1',a,30000000,'SINGLE','CTGTAGGCACCATCAAT') for a in ['SRR9005127','SRR9005126']]+[('GCF_000011065.1',a,20000000,'SINGLE') for a in ['SRR9005128','SRR9005129']])
S['rk']=S.groupby('sp').cumcount(); S=S.sort_values(['rk','ok'],ascending=[True,False])
w('L_b1.txt',[(x.asm,x.run,3000000,'PAIRED') for x in S[S.rk==0].itertuples()])
w('L_b2.txt',[(x.asm,x.run,3000000,'PAIRED') for x in S[(S.rk>0)&(S.ok>0)].itertuples()])
print([sum(1 for _ in open(C+'/'+f)) for f in ['L_bt.txt','L_b1.txt','L_b2.txt']])
x=R[R.bioproject=='PRJNA316931'];print(x[['acc','organism','assay_type','librarylayout','mbases','avgspotlen','libraryselection','sample_name','attr']].to_string(max_colwidth=330))
x=R[(R.bioproject=='PRJNA635152')];print(x[['acc','library_name','mbytes']].to_string())

# ---- step 14
open(W+'/code/csra.py','w').write('''"""runs stored with their alignments (reference = same sequence as RefSeq): read positions straight from the run. csra.py asm run contig"""
import sys,os,subprocess,json,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import rnalib as R
a,run,ctg=sys.argv[1:4]; sra=f'{R.C}/sra/{run}'; out=f'{R.C}/frag/{a}.{run}.npz'
if os.path.exists(out): sys.exit()
subprocess.run(['curl','-sf','--retry','4','-m','900','-o',sra,f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'],check=True)
P=subprocess.Popen(f"vdb-dump {sra} -T PRIMARY_ALIGNMENT -C REF_POS,REF_LEN,REF_ORIENTATION,MAPQ -f tab",shell=True,stdout=subprocess.PIPE,text=True)
import pandas as pd
d=pd.read_csv(P.stdout,sep='\\t',header=None,names=['p','n','o','q']); tot=len(d); d=d[d.q>=10]; rv=d.o.astype(str).str.lower().eq('true').values
np.savez_compressed(out,c=np.zeros(len(d),np.int16),s=d.p.values.astype(np.int32),e=(d.p+d.n).values.astype(np.int32),r=rv,l=d.n.values.astype(np.int16),ref=np.array([ctg]),info=np.array(json.dumps(dict(run=run,asm=a,reads=tot,overall=100,pe=False))))
os.remove(sra); print(run,a,len(d),tot,rv.mean(),flush=True)
''')
print(cp[cp.organism.str.contains('fritschii|Fischerella')][['organism','assembly','locus_tag','upstream_neighbour','downstream_neighbour','same_strand_both','hairpin_score']].to_string())
bt=open(C+'/L_bt.txt').read().replace('CTGTAGGCACCATCAAT','AGATCGGAAGAGC')
fj=[('GCF_000016645.1',a,20000000,'PAIRED') for a in ['SRR11851579','SRR11851592','SRR11851589']]
open(C+'/L_all.txt','w').write(''.join(' '.join(map(str,r))+'\n' for r in fj)+bt+open(C+'/L_b1.txt').read()+open(C+'/L_b2.txt').read())
for r in R[(R.bioproject=='PRJNA540869')].acc: pass
print(sum(1 for _ in open(C+'/L_all.txt')))

# ---- step 19
try:

    import io,openpyxl,warnings; warnings.filterwarnings('ignore')
    PB='https://pmc-oa-opendata.s3.amazonaws.com/'
    def files(p):
        x=requests.get(PB+f'?list-type=2&prefix={p}.&max-keys=300',timeout=60).text; return [k for k in re.findall(r'<Key>([^<]*)',x) if re.search(r'\.(xlsx|xls|csv|txt|zip|pdf|docx)$',k)]
    bt_ids=re.compile(r'BT_?(0352|1206|2321|2322|0351|0353|1205|1207|2320|2323)(?!\d)|\bQ8AA12\b')
    def scanx(p,pat,show=3):
        for k in files(p):
            if not k.endswith('.xlsx'): continue
            try: wb=openpyxl.load_workbook(io.BytesIO(requests.get(PB+k,timeout=120).content),read_only=True,data_only=True)
            except Exception as e: print(k,'ERR',e); continue
            for ws in wb:
                n=0;hits=[]
                for i,r in enumerate(ws.iter_rows(values_only=True)):
                    n+=1
                    if i==0: hd=r
                    t=' | '.join(str(x) for x in r if x is not None)
                    if pat.search(t): hits.append((i,t[:260]))
                print(k.split('/')[-1],ws.title,n,len(hits))
                for h in hits[:show]: print('   ',h)
    print(pd.read_csv(C+'/loci.csv').query("asm=='GCF_000011065.1'")[['tag','up','dn','score','up_product','dn_product']])
    g_=[l for l in open(C+'/genomes/GCF_000011065.1.genomic.gff') if 'BT_RS11710;' in l and 'old_locus' in l]; print(g_[0][-60:])
except Exception:
    __import__("builtins").print("cell 19 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 20
print(pd.read_csv(C+'/loci.csv').query("asm=='GCF_000011065.1'").iloc[:,:].to_string())
for p in ['PMC9397113','PMC6222051','PMC10994844','PMC11601342','PMC9414779','PMC8931616']: print('##',p); scanx(p,bt_ids,8)

# ---- step 21
def xl(k,**kw): return pd.read_excel(io.BytesIO(requests.get(PB+k,timeout=120).content),**kw)
a=xl('PMC6222051.1/sph004182696st1.xlsx',header=None); m=a.apply(lambda r: bool(re.search(r'BT_?(0352|1206|0351|0353|1205|1207)(?!\d)',' '.join(map(str,r)))),axis=1)
hdr=next(i for i in range(6) if 'BT' in str(a.iloc[i+1].tolist()) ); print(a.iloc[:2,:26].T.to_string()); print(a[m].iloc[:,:26].T.to_string())
t=xl('PMC10994844.1/41564_2024_1642_MOESM3_ESM.xlsx',sheet_name='S Table 11',header=None)
print(t.iloc[:4,:46].T.to_string())

# ---- step 22
try:

    import contextlib
    h=[i for i in range(12) if 'Majority' in ' '.join(map(str,a.iloc[i])) or 'Locus' in ' '.join(map(str,a.iloc[i])) or 'Protein' in ' '.join(map(str,a.iloc[i]))]
    print(h, [str(x)[:28] for x in a.iloc[h[-1]].tolist()[:16]] if h else a.iloc[:8,:5].map(lambda x:str(x)[:30]))
    for r in a[m].itertuples(index=False): print([str(x)[:22] for x in r[:19]])
    # co-variation across the 14 conditions per block
    d1=t.iloc[2:].copy(); 
    def blk(at,cols):
        x=d1[[at]+cols].copy(); x['g']=x[at].astype(str).str.extract(r'locus_tag=(BT_\w+)')[0]; x=x.dropna(subset=['g']).drop_duplicates('g').set_index('g')[cols].astype(float); return np.log2(x/x.sum()*1e6+1)
    X=blk(9,list(range(10,24))); Y=blk(33,list(range(34,48))) if t.shape[1]>=48 else None
    print(X.shape, None if Y is None else Y.shape)
    num=lambda s:int(s.split('_')[1])
    for nm,Z in(('stress',X),('carbon',Y)):
        Z=Z[Z.mean(axis=1)>3]
        if Z is None: continue
        for g1,g2,g3 in(('BT_0353','BT_0352','BT_0351'),('BT_1205','BT_1206','BT_1207')):
            print(nm,g2,'r with up',round(np.corrcoef(Z.loc[g1],Z.loc[g2])[0,1],2),'down',round(np.corrcoef(Z.loc[g2],Z.loc[g3])[0,1],2),'range log2',round(float(np.ptp(Z.loc[g2])),1))
        rn=Z.sample(400,random_state=1).values; cc=np.corrcoef(rn)[np.triu_indices(400,1)]; print('random pairs median r',np.median(cc).round(2),'95th',np.quantile(cc,.95).round(2))
except Exception:
    __import__("builtins").print("cell 22 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ---- step 23
at=[c for c in t.columns if t[c].astype(str).str.contains('locus_tag=BT_0352').any()]; print(at,t.shape,t.iloc[1].astype(str).str[:30].tolist())
nums=lambda s:[c for c in t.columns if c>s and pd.to_numeric(t.iloc[2:200,c],errors='coerce').notna().mean()>.9]
bl={'stress':(at[0],[c for c in nums(at[0]) if c<at[1]]),'carbon':(at[1],nums(at[1]))}
for nm,(ac,cl) in bl.items():
    Z=blk(ac,cl); Z=Z[Z.mean(axis=1)>3]; print(nm,Z.shape)
    for g1,g2,g3 in(('BT_0353','BT_0352','BT_0351'),('BT_1205','BT_1206','BT_1207')):
        if g2 in Z.index: print(g2,'r up',round(np.corrcoef(Z.loc[g1],Z.loc[g2])[0,1],2),'r down',round(np.corrcoef(Z.loc[g2],Z.loc[g3])[0,1],2),'range log2',round(float(np.ptp(Z.loc[g2])),1), Z.loc[[g1,g2,g3]].mean(axis=1).round(1).tolist())
    rn=Z.sample(400,random_state=1).values; cc=np.corrcoef(rn)[np.triu_indices(400,1)]; print('random pairs median r',np.median(cc).round(2),'95th',np.quantile(cc,.95).round(2))
s6=xl('PMC10994844.1/41564_2024_1642_MOESM3_ESM.xlsx',sheet_name=None,header=None)
for k,v in s6.items(): print(k,v.shape,str(v.iloc[0].dropna().tolist())[:200])

# ---- step 24
v=s6['S Table 2']; print(v.head(4).to_string()[:900])
x=v[v.apply(lambda r: bool(re.search(r'BT_?(0351|0352|0353|1205|1206|1207)(?!\d)',' '.join(map(str,r)))),axis=1)]; print(x.to_string())
v=s6['S Table 12']; print(v.iloc[:2].to_string()[:500])

# ---- step 25
import sys; sys.path.insert(0,W+'/code'); import rnalib as RL, json
def track(asm,runs,seq,strand,lo,hi,flip=None,cap=None):
    """sense coverage, 5' ends, 3' ends over lo..hi in genome coordinates, summed over runs"""
    n=hi-lo; cov=np.zeros(n);f5=np.zeros(n);f3=np.zeros(n)
    for r in runs:
        z=np.load(f'{C}/frag/{asm}.{r}.npz'); k=[str(x) for x in z['ref']].index(seq); rv=z['r'] if not (flip and flip.get(r)) else ~z['r']
        m=(z['c']==k)&(rv==(strand=='-'))&(z['e']>lo)&(z['s']<hi); s=z['s'][m]-lo;e=z['e'][m]-lo
        d=np.zeros(n+1);np.add.at(d,np.clip(s,0,n),1);np.add.at(d,np.clip(e,0,n),-1);cov+=np.cumsum(d)[:-1]
        a_,b_=(s,e-1) if strand=='+' else (e-1,s)
        for arr,x in((f5,a_),(f3,b_)): x=x[(x>=0)&(x<n)]; np.add.at(arr,x,1)
    return cov,f5,f3
L0=pd.read_csv(C+'/loci.csv'); fjL=L0[L0.asm=='GCF_000016645.1']; rn=['SRR10100145','SRR10100144','SRR10100143'];rb=['SRR10100142','SRR10100141','SRR10100140']
out=[]
for t in fjL.itertuples():
    fw=t.strand=='+'; Ue=t.up_end if fw else t.up_start; Ds=t.dn_start if fw else t.dn_end
    pts=[('U',Ue-200,Ue) if fw else ('U',Ue,Ue+200),('gapU',Ue,t.start) if fw else ('gapU',t.end,Ue),('X',t.start,t.end),('gapD',t.end,Ds) if fw else ('gapD',Ds,t.start),('D',Ds,Ds+200) if fw else ('D',Ds-200,Ds)]
    r=dict(tag=t.tag,score=t.score)
    for nm,runs in(('rna',rn),('ribo',rb)):
        for p,lo,hi in pts: r[nm+'_'+p]=round(track(t.asm,runs,t.seq,t.strand,lo,hi)[0].mean(),1) if hi>lo else None
    out.append(r)
print(pd.DataFrame(out).to_string())

# ---- step 26
import functools,glob
@functools.lru_cache(12)
def LZ(asm,r):
    z=np.load(f'{C}/frag/{asm}.{r}.npz'); d={k:z[k] for k in('c','s','e','r')}; d['ref']=[str(x) for x in z['ref']]; d['info']=json.loads(str(z['info']))
    o=np.lexsort((d['s'],d['c'])); 
    for k in('c','s','e','r'): d[k]=d[k][o]
    return d
def track(asm,runs,seq,strand,lo,hi,flip=None):
    n=hi-lo; cov=np.zeros(n);f5=np.zeros(n);f3=np.zeros(n)
    for r in runs:
        z=LZ(asm,r); k=z['ref'].index(seq); i0,i1=np.searchsorted(z['c'],[k,k+1]); q0,q1=np.searchsorted(z['s'][i0:i1],[lo-1100,hi]); sl=slice(i0+q0,i0+q1); rv=z['r'][sl]; rv=~rv if flip and flip.get(r) else rv
        s=z['s'][sl];e=z['e'][sl]; m=(rv==(strand=='-'))&(e>lo); s=s[m]-lo;e=e[m]-lo
        d=np.zeros(n+1);np.add.at(d,np.clip(s,0,n),1);np.add.at(d,np.clip(e,0,n),-1);cov+=np.cumsum(d)[:-1]
        a_,b_=(s,e-1) if strand=='+' else (e-1,s)
        for arr,x in((f5,a_),(f3,b_)): x=x[(x>=0)&(x<n)]; np.add.at(arr,x,1)
    return cov,f5,f3
for f in glob.glob(C+'/frag/*.npz'):
    i=json.loads(str(np.load(f)['info'])); print(i, 'kept',len(np.load(f)['s']))
print(open(C+'/sra/SRR11851579.log').read())

# ---- step 28
def ends(asm,runs,tag,pad=120,top=12):
    t=L0[(L0.asm==asm)&(L0.tag==tag)].iloc[0]; fw=t.strand=='+'; lo,hi=t.start-pad-80,t.end+pad+80; cov,f5,f3=track(asm,runs,t.seq,t.strand,lo,hi)
    tr=lambda g:(g-t.start if fw else t.end-1-g)   # position relative to first base of the coding sequence
    arms=[sorted((tr(t.left0),tr(t.left1-1))),sorted((tr(t.right0),tr(t.right1-1)))]
    print(tag,'len',t.end-t.start,'arms',arms,'up gene end',tr(t.up_end-1 if fw else t.up_start),'down start',tr(t.dn_start if fw else t.dn_end-1))
    for nm,f in(('5p',f5),('3p',f3)):
        o=np.argsort(-f)[:top]; print(nm,sorted([(int(tr(lo+i)),int(f[i])) for i in o]),'mean',round(f.mean(),2))
have=[r for r in T.acc if os.path.exists(f'{C}/frag/GCF_000011065.1.{r}.npz')]; print(have)
for g in ('BT_RS01720','BT_RS06090'): ends('GCF_000011065.1',have,g)

# ---- step 29
x=T[T.title.str.contains('Arabinose|Glucose|Control|Heat')]; print(x[['title','acc','mbases','avgspotlen']].to_string())
y=x[x.title.str.contains('Arabinose')].acc.tolist()
open(C+'/L_ara.txt','w').write(''.join(f'GCF_000011065.1 {r} 9 SINGLE AGATCGGAAGAGC\n' for r in y)); print(y)

# ---- step 31
have=[r for r in T.acc if os.path.exists(f'{C}/frag/GCF_000011065.1.{r}.npz')]; print(have)
# element-level depth in Fj paired-end libraries (rRNA-depleted?), all 11 copies
pe=[r for r in ['SRR11851579','SRR11851592','SRR11851589','SRR11851581','SRR11851591','SRR11851578'] if os.path.exists(f'{C}/frag/GCF_000016645.1.{r}.npz')]
def flipof(asm,runs):
    g=RL.genes(asm); import importlib,feat as FE; o={}
    for r in runs:
        z=LZ(asm,r); q=dict(z); _,sf,raw=FE.orient(q,g); o[r]=raw<.5; print(r,round(raw,2),json.loads(str(np.load(f'{C}/frag/{asm}.{r}.npz')['info']))['reads'],np.median(z['e']-z['s']))
    return o
FL=flipof('GCF_000016645.1',pe)
out=[]
for t in fjL.itertuples():
    fw=t.strand=='+'; Ue=t.up_end if fw else t.up_start; Ds=t.dn_start if fw else t.dn_end
    pts=[('U',Ue-200,Ue) if fw else ('U',Ue,Ue+200),('gapU',Ue,t.start) if fw else ('gapU',t.end,Ue),('X',t.start,t.end),('gapD',t.end,Ds) if fw else ('gapD',Ds,t.start),('D',Ds,Ds+200) if fw else ('D',Ds-200,Ds)]
    r=dict(tag=t.tag,score=t.score)
    for p,lo,hi in pts:
        c,f5,f3=track(t.asm,pe,t.seq,t.strand,lo,hi,FL); r[p]=round(c.mean(),1); r['min_'+p]=int(c.min())
    out.append(r)
print(pd.DataFrame(out).to_string())

# ---- step 32
for g in ('FJOH_RS06140','FJOH_RS17850','FJOH_RS02355','FJOH_RS03760','FJOH_RS03890'):
    print(L0[L0.tag==g].score.iloc[0]); ends('GCF_000016645.1',rn,g,top=9)
# is it general? arm coverage relative to flanks for non-family inverted repeats of similar strength in the same genome
o=pd.read_pickle(C+'/feat/GCF_000016645.1.SRR10100145.pkl')['F']; o=o[o.same]; rows=[]
for t in o.itertuples():
    x=max(0,t.start-160);hi=t.end+160; c=track(t.asm,rn,t.seq,t.strand,x,hi)[0]; arm=np.r_[c[t.l0-x:t.l1-x],c[t.r0-x:t.r1-x]].mean(); xx=c[t.start-x:t.end-x].mean(); fl=np.r_[track(t.asm,rn,t.seq,t.strand,(t.Ue if t.strand=='+' else t.De)-200,(t.Ue if t.strand=='+' else t.De))[0],track(t.asm,rn,t.seq,t.strand,(t.Ds if t.strand=='+' else t.Us),(t.Ds if t.strand=='+' else t.Us)+200)[0]].mean()
    rows.append((t.fam,t.score,arm/max(fl,1),xx/max(fl,1)))
q=pd.DataFrame(rows,columns=['fam','score','arm','X']); q['c']=pd.cut(q.score,[0,16,24,30,100],right=False); print(q.groupby(['fam','c']).agg(n=('arm','size'),arm=('arm','median'),X=('X','median')))

# ---- step 33
minus=[r for r in T[T.title.str.match(r'WT rep')].acc if os.path.exists(f'{C}/frag/GCF_000011065.1.{r}.npz')]; print(len(minus))
for g in ('BT_RS01720','BT_RS06090'): ends('GCF_000011065.1',minus,g,top=12)
t=L0[L0.tag=='BT_RS06090'].iloc[0]; cov=track(t.asm,minus,t.seq,'+',1502700,1503700)[0]; print([int(cov[i:i+25].mean()) for i in range(0,1000,25)])

# ---- step 34
R0=pd.read_pickle(C+'/sra_rna.pkl'); x=R0[(R0.bioproject=='PRJNA1033390')|R0.organism.str.contains('Cyanobacterium aponinum')]
print(x[['acc','organism','assay_type','librarylayout','platform','mbases','mbytes','avgspotlen','library_name','libraryselection']].to_string())
print(cp[cp.organism.str.contains('Cyanobacterium')][['organism','assembly','locus_tag','upstream_neighbour','downstream_neighbour','same_strand_both','hairpin_score']].to_string())

# ---- step 37
import importlib,feat,agg; importlib.reload(feat); importlib.reload(agg)
for a_,r_ in (('GCF_002813575.1','SRR28642417'),('GCF_000016645.1','SRR11851581')):
    f=f'{C}/frag/{a_}.{r_}.npz'; print(feat.run(f)); o=pd.read_pickle(f'{C}/feat/{a_}.{r_}.pkl'); F=agg.met(o); fm,ct=agg.match(F)
    print(fm[['tag','score','gapU','gapD','nU','nX','naX','nD','brU','brD','dipU','dipD','p5U','p5D','p3U','p3D','rel','du']].round(2).to_string()); print('control medians',ct[['gapU','gapD','brU','brD','dipU','dipD','p5U','p5D','p3U','p3D','rel']].median().round(2).to_dict(),len(ct))

# ---- step 38
for nm,rs in (('noTEX pooled',['SRR24923262']),('TEX pooled',['SRR24923261'])):
    print('=====',nm); 
    for g in ('BT_RS01720','BT_RS06090'): ends('GCF_000011065.1',rs,g,top=12)
print({r:len(LZ('GCF_000011065.1',r)['s']) for r in ('SRR24923262','SRR24923261')})
S_=RL.fasta('GCF_000011065.1')['NC_004663.1']; q=RL.rc(S_[425642-430:425642+60]) 
t=L0[L0.tag=='BT_RS01720'].iloc[0]; print('right arm region (+340..+440):',RL.rc(S_[t.end-440:t.end-340]))

# ---- step 39
plus=[r for r in T[T.title.str.contains('TEX rep|- TEX')].acc if os.path.exists(f'{C}/frag/GCF_000011065.1.{r}.npz')]; mn=[r for r in T[T.title.str.match('WT rep')|T.title.str.contains('noTEX')].acc if os.path.exists(f'{C}/frag/GCF_000011065.1.{r}.npz')]
print(len(mn),len(plus))
G=RL.genes('GCF_000011065.1')
def cnt(rs,seq,sd,lo,hi): return int(track('GCF_000011065.1',rs,seq,sd,lo,hi)[1].sum())
cd=G[G.kind=='CDS']; smp=cd.sample(600,random_state=2); a_=sum(cnt(mn,q.seq,q.strand,q.start,q.end) for q in smp.itertuples()); b_=sum(cnt(plus,q.seq,q.strand,q.start,q.end) for q in smp.itertuples()); print('coding background TEX- / TEX+',a_,b_,a_/b_)
from scipy.stats import fisher_exact
for g in ('BT_RS01720','BT_RS06090'):
    t=L0[L0.tag==g].iloc[0]; fw=t.strand=='+'; ln=t.end-t.start
    for nm,x0,x1 in (('left gap',-50,0),('coding',0,ln-35),('CDS end to left edge of right arm',ln-35,ln+12 if g=='BT_RS06090' else ln+35),('right arm to next gene',ln+12 if g=='BT_RS06090' else ln+35,ln+85)):
        lo,hi=(t.start+x0,t.start+x1) if fw else (t.end-x1,t.end-x0); m_,p_=cnt(mn,t.seq,t.strand,lo,hi),cnt(plus,t.seq,t.strand,lo,hi); print(g,nm,x1-x0,'nt  TEX-',m_,'TEX+',p_,'OR',round((m_+.5)/(p_+.5)/(a_/b_),2),'p',round(fisher_exact([[m_,p_],[a_,b_]])[1],4))

# ---- step 40
src='''"""5' ends just before the right hairpin arm: native (TEX-) versus exonuclease treated (TEX+) libraries of B. thetaiotaomicron, against the same window in ordinary genes"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,feat as F,numpy as np,pandas as pd
a='GCF_000011065.1'; t=pd.read_csv(R.C+'/bt_geo.csv'); 
mn=[r for r in t[t.title.str.match('WT rep. (ELP|MLP|stat)')|t.title.str.contains('noTEX')].acc if os.path.exists(f'{R.C}/frag/{a}.{r}.npz')]
pl=[r for r in t[t.title.str.contains('WT TEX rep|- TEX')].acc if os.path.exists(f'{R.C}/frag/{a}.{r}.npz')]
g,T=F.triples(a); g=g.copy(); size={k:len(v) for k,v in R.fasta(a).items()}
W=(('stop',-35,36),('coding',None,-35))
out={}
for run in mn+pl:
    z,info=F.load(f'{R.C}/frag/{a}.{run}.npz'); rev,sf,raw=F.orient(z,g); ref=[str(x) for x in z['ref']]; res={}
    for k,c in enumerate(ref):
        for sd in '+-':
            m=(z['c']==k)&(rev==(sd=='-')); p=z['s'][m] if sd=='+' else z['e'][m]-1
            cs=np.r_[0,np.cumsum(np.bincount(p,minlength=size[c]+1))]; q=g[(g.seq==c)&(g.strand==sd)]
            def w(lo,hi):
                lo=np.clip(lo,0,size[c]);hi=np.clip(hi,0,size[c]); return cs[hi]-cs[lo]
            s,e=q.start.values,q.end.values
            x=(w(e-35,e+36),w(s,e-35)) if sd=='+' else (w(s-36,s+35),w(s+35,e))
            for i,u,v in zip(q.index,*x): res[i]=(u,v)
    r=pd.DataFrame.from_dict(res,orient='index',columns=['stop','cod']); out[run]=r; print(run,run in mn,round(sf,2),int(r.cod.sum()),flush=True)
pd.to_pickle((g,T,mn,pl,out),R.C+'/tex.pkl')
'''
import os; os.chdir(W) if 'W' in globals() and isinstance(W,str) and os.path.isdir(str(W)) else None
open(STR_WORK+'/rna/code/tex.py','w').write(src)
import subprocess
r=subprocess.run(['python','code/tex.py'],cwd=STR_WORK+'/rna',capture_output=True,text=True);print(r.stdout,r.stderr[-800:])
import pandas as pd,numpy as np
g,Tt,mn,pl,o=pd.read_pickle(STR_WORK+'/rna/.cache/tex.pkl')
S=lambda rs,c:sum(o[r][c] for r in rs)
d=pd.DataFrame({'sm':S(mn,'stop'),'sp':S(pl,'stop'),'cm':S(mn,'cod'),'cp':S(pl,'cod')}).join(g[['tag','kind','product','start','end']])
N=d.cm[d.kind=='CDS'].sum()/d.cp[d.kind=='CDS'].sum(); print('coding ratio',N)
d['l2']=np.log2((d.sm+.5)/(d.sp+.5)/N)
d['share']=d.sm/(d.sm+d.cm)
tr=Tt[~Tt.fam].set_index('tag'); 
for nm,q in {'all CDS':d[(d.kind=='CDS')],'control middle genes':d[d.tag.isin(tr.index)],'control hairpin>=30':d[d.tag.isin(tr.index[tr.score>=30])]}.items():
    for k in(20,40):
        h=q[q.sm>=k]; print(nm,'TEX- >=',k,'n',len(h),'l2 quantiles',h.l2.quantile([.05,.25,.5,.75,.95]).round(2).tolist(),'share>',[round((h.l2>=x).mean(),3) for x in(1.9,2.5)],'share median',round(h.share.median(),2))
f=d[d['product'].str.contains(R.FAM.pattern if 'R' in globals() and hasattr(R,'FAM') else 'four helix bundle protein|S23 ribosomal protein',case=False,na=False)]
print(f.to_string())
fi=f.index
print(pd.DataFrame({r:o[r].loc[fi,'stop'] for r in mn+pl}).T.to_string())

# ---- step 42
print('g' in globals(), 'R0' in globals())

# ---- step 44
# exact place of the 5' ends at BT_0352 and BT_1206, percentile against ordinary genes, per-library exact test
import pandas as pd,numpy as np,sys,os
WD=STR_WORK+'/rna'; os.chdir(WD); sys.path.insert(0,WD+'/code')
import rnalib as R,feat as F
g,Tt,mn,pl,o=pd.read_pickle('.cache/tex.pkl'); a='GCF_000011065.1'
S=lambda rs,c:sum(o[r][c] for r in rs)
d=pd.DataFrame({'sm':S(mn,'stop'),'sp':S(pl,'stop'),'cm':S(mn,'cod'),'cp':S(pl,'cod')}).join(g[['tag','kind','product','start','end','seq','strand']]); d=d[d.kind=='CDS']
N=d.cm.sum()/d.cp.sum(); d['l2']=np.log2((d.sm+.5)/(d.sp+.5)/N); d['share']=(d.sm)/(d.sm+d.cm); d['len']=d.end-d.start
h=d[(d.sm>=40)&~d.tag.isin(['BT_RS01720','BT_RS06090'])]; k=h[h.len.between(240,480)]
nxt=set(Tt.tag)
for t in('BT_RS01720','BT_RS06090'):
    x=d[d.tag==t].iloc[0]; print(t,'l2',round(x.l2,2),'pct all',round((h.l2<x.l2).mean(),3),len(h),'short',round((k.l2<x.l2).mean(),3),len(k),'share',round(x.share,2),'pct',round((k.share<x.share).mean(),3),'both',round(((k.share>=x.share)&(k.l2>=x.l2)).mean(),4), round(((h.share>=x.share)&(h.l2>=x.l2)).mean(),4))
d.to_csv('.cache/tex_table.csv',index=False)
# position profile
P={}
for run in mn+pl:
    z,info=F.load(f'.cache/frag/{a}.{run}.npz'); rev,sf,raw=F.orient(z,g); ref=[str(x) for x in z['ref']]
    for t in('BT_RS01720','BT_RS06090'):
        q=g[g.tag==t].iloc[0]; m=(z['c']==ref.index(q.seq))&(rev==(q.strand=='-'))&(z['s']<q.end+500)&(z['e']>q.start-500)
        s,e=z['s'][m],z['e'][m]; p5=(s-q.start) if q.strand=='+' else (q.end-e); p3=(e-1-q.start) if q.strand=='+' else (q.end-1-s)
        P[t,run]=(p5,p3,e-s)
pd.to_pickle(P,'.cache/bt_ends.pkl')
L=R.loci(a); print(L[['tag','start','end','strand','score','left0','left1','right0','right1','up_end','dn_start','up_start','dn_end']].to_string())
for t in('BT_RS01720','BT_RS06090'):
    q=L[L.tag==t].iloc[0]; f=lambda u,v:(u-q.start,v-q.start) if q.strand=='+' else (q.end-v,q.end-u); print(t,'len',q.end-q.start,'arms',f(q.left0,q.left1),f(q.right0,q.right1),'gap to next',(q.dn_start-q.start) if q.strand=='+' else q.end-q.dn_end)
    for nm,rs in(('TEX-',mn),('TEX+',pl)):
        v=np.concatenate([P[t,r][0] for r in rs]); u,c=np.unique(v[(v>=-60)&(v<520)],return_counts=True); i=np.argsort(-c)[:14]; print(nm,sorted((int(a_),int(b_)) for a_,b_ in zip(u[i],c[i])))

# ---- step 46
import subprocess
r=subprocess.run(['python','code/feat.py']+[f'.cache/frag/GCF_000011065.1.{x}.npz' for x in('SRR9005128','SRR9005129','SRR24923264')],capture_output=True,text=True,cwd=WD);print(r.stdout,r.stderr[-500:])
X={x:pd.read_pickle(f'.cache/feat/{a}.{x}.pkl') for x in('SRR9005126','SRR9005127','SRR9005128','SRR9005129','SRR24923264')}
for k,v in X.items(): print(k,v['info'],v['frag'],round(v['raw'],2),v['n_cds'])
q=g.reset_index(drop=True); ln=(q.end-q.start).values; cd=(q.kind=='CDS').values
def T1(o,sub=True):
    n=(o['genes'].n-(o['genes'].na if sub else 0)).clip(lower=0).values; dd=n/ln; return n,dd/dd[cd].sum()*1e6
n,t=zip(*[T1(X[k]) for k in('SRR9005126','SRR9005127','SRR9005128','SRR9005129')])
E=q[['tag','product','kind']].copy();E['len']=ln;E['ribo_n']=n[0]+n[1];E['rna_n']=n[2]+n[3];E['te']=np.log2(((t[0]+t[1])/2+5)/((t[2]+t[3])/2+5));E['rna']=(t[2]+t[3])/2;E['ribo']=(t[0]+t[1])/2
E=E[(E.kind=='CDS')]; print(E[E.tag.isin(['BT_RS01720','BT_RS06090','BT_RS11710']+list(L.tag)+[x for y in L.tag for x in Tt.set_index('tag').loc[[y],['up','dn']].values.ravel()])].round(2).to_string())
s=E[(E.rna_n>=50)&E.len.between(240,480)]; print(len(s),s.te.describe(),s.ribo_n.median(), np.corrcoef(np.log2(t[0][cd]+5),np.log2(t[1][cd]+5))[0,1], np.corrcoef(np.log2(t[0][cd]+5),np.log2(t[2][cd]+5))[0,1])

# ---- step 47
print('ok')

# ---- step 48
o=X['SRR24923264']; G=o['genes'].set_index('tag'); print(G.loc[['BT_RS01710','BT_RS01715','BT_RS01720','BT_RS01725','BT_RS06085','BT_RS06090','BT_RS06095']])
z,info=F.load(f'.cache/frag/{a}.SRR24923264.npz'); rev,sf,raw=F.orient(z,g); ref=[str(x) for x in z['ref']]
for t in('BT_RS01720','BT_RS06090'):
    q=g[g.tag==t].iloc[0]; w=(z['c']==ref.index(q.seq))&(rev==(q.strand=='-'))&(z['s']<q.end+700)&(z['e']>q.start-700); s_,e_=z['s'][w],z['e'][w]
    p5=(s_-q.start) if q.strand=='+' else (q.end-e_); p3=(e_-1-q.start) if q.strand=='+' else (q.end-1-s_); W=np.arange(-600,800); cov=np.array([((p5<=x)&(p3>=x)).sum() for x in W]); print(t,'reads',w.sum()); print([(int(x),int(cov[x+600])) for x in range(-300,701,25)])
    for nm,v in(("5'",p5),("3'",p3)):
        u,c=np.unique(v[(v>=-120)&(v<520)],return_counts=True); i=np.argsort(-c)[:12]; print(nm,sorted((int(x),int(y)) for x,y in zip(u[i],c[i])))
    np.save(f'.cache/ara_{t}.npy',np.stack([W,cov]))
print(t2:=pd.read_csv('.cache/bt_geo.csv').query("acc in ['SRR24923264','SRR24923290']").to_string())

# ---- step 54
ca='GCF_038630775.1'; gs=R.fasta(ca); gg=R.genes(ca); le,ri='CTGACGTTACGCACTTATTG','CTTTTTGCGTAACATCAG'
import re
EL=[]
for c,s_ in gs.items():
    for sd,q in(('+',s_),('-',R.rc(s_))):
        for m in re.finditer(le,q):
            j=q.find(ri,m.start()); 
            if j<0 or j-m.start()>900: continue
            x0,x1=m.start(),j+len(ri)
            if sd=='-': x0,x1=len(q)-x1,len(q)-x0
            EL.append((c,x0,x1,sd))
EL=pd.DataFrame(EL,columns=['seq','x0','x1','sd']); print(len(EL),(EL.x1-EL.x0).tolist())
z,info=F.load(f'.cache/frag/{ca}.SRR26621744.npz'); rev,sf,raw=F.orient(z,gg); print(info,round(raw,2),sf); ref=[str(x) for x in z['ref']]
rows=[]
for t in EL.itertuples():
    q=gg[(gg.seq==t.seq)]; ins=q[(q.start>=t.x0-20)&(q.end<=t.x1+20)]; lf=q[q.end<=t.x0+30].iloc[-1:] ; rt=q[q.start>=t.x1-30].iloc[:1]
    w=(z['c']==ref.index(t.seq))&(z['s']<t.x1+600)&(z['e']>t.x0-600); s_,e_,r_=z['s'][w],z['e'][w],rev[w]; 
    fam=ins[ins['product'].str.contains('four helix')]
    osd=fam.strand.iloc[0] if len(fam) else t.sd
    k=(r_==(osd=='-')) if sf>=.7 else np.ones(len(r_),bool); s1,e1=s_[k],e_[k]
    cr=lambda p:int(((s1<=p-15)&(e1>=p+15)).sum()); 
    A_,B_=(t.x0,t.x1) if osd=='+' else (t.x1,t.x0)
    fl=lambda p:int(((s1<=p-215)&(e1>=p-185)).sum())
    rows.append(dict(x0=t.x0,len=t.x1-t.x0,ends=t.sd,orf=osd,fam=len(fam),L=lf['product'].iloc[0][:32] if len(lf) else '',Ls=lf.strand.iloc[0] if len(lf) else '',R=rt['product'].iloc[0][:32] if len(rt) else '',Rs=rt.strand.iloc[0] if len(rt) else '',cross5=cr(A_),cross3=cr(B_),out5=cr(A_-150 if osd=='+' else A_+150),out3=cr(B_+150 if osd=='+' else B_-150),anti5=int(((s_[~k]<=A_-15)&(e_[~k]>=A_+15)).sum()),anti3=int(((s_[~k]<=B_-15)&(e_[~k]>=B_+15)).sum())))
CA=pd.DataFrame(rows); print(CA.to_string())

# ---- step 55
# F. johnsoniae translation efficiency values for the figure (antisense subtracted), saved
fj='GCF_000016645.1'; qf=R.genes(fj); lnf=(qf.end-qf.start).values; cdf=(qf.kind=='CDS').values
def T2(r):
    G_=pd.read_pickle(f'.cache/feat/{fj}.{r}.pkl')['genes']; n_=(G_.n-G_.na).clip(lower=0).values; dd=n_/lnf; return n_,dd/dd[cdf].sum()*1e6
rb=[T2(r) for r in('SRR10100142','SRR10100141','SRR10100140')]; rn=[T2(r) for r in('SRR10100145','SRR10100144','SRR10100143')]
TE=qf[['tag','product','start','end']].copy(); TE['te']=np.mean([np.log2((b[1]+.5)/(n_[1]+.5)) for b,n_ in zip(rb,rn)],0); TE['rna_n']=sum(x[0] for x in rn); TE['ribo_n']=sum(x[0] for x in rb); TE['len']=lnf
Tj=pd.read_pickle(f'.cache/feat/{fj}.SRR10100145.pkl')['F'].query('fam'); fam=TE.tag.isin(Tj.tag); nb_=TE.tag.isin(list(Tj.up)+list(Tj.dn))&~fam
TE['group']=np.where(fam,'family',np.where(nb_,'neighbour',np.where(TE.len.between(240,480),'short','other'))); TE=TE[cdf&(TE.rna_n>=60)]; TE.to_csv('.cache/te_fj.csv',index=False)
from scipy.stats import mannwhitneyu as MW
print(TE.groupby('group').te.describe().round(2)); f_=TE[TE.group=='family'].te
print(MW(f_,TE[TE.group=='short'].te).pvalue,MW(f_,TE[TE.group=='neighbour'].te).pvalue, 'fold',2**(TE[TE.group=='short'].te.median()-f_.median()))
print(TE[TE.group=='family'].round(2).to_string())
hy=TE[(TE.group=='short')&TE['product'].str.contains('hypothetical')]; print('hypothetical short',len(hy),hy.te.median(),MW(f_,hy.te).pvalue,'percentile of family median among short',(TE[TE.group=='short'].te<f_.median()).mean())

# ---- step 58
rng=np.random.default_rng(5)
P=pd.read_csv('.cache/pairs.csv'); A=pd.read_csv('.cache/all_copies.csv'); f1=pd.read_csv('.cache/f1.csv'); c1=pd.read_csv('.cache/c1.csv')
# up- and downstream gene separately
from scipy.stats import wilcoxon
D=P[P.kind=='direct']; key=['phylum','U','D']
for w in 'UD': P['l'+w]=np.log2(P['tpm'+w]+1)
D=P[P.kind=='direct']; m=D.groupby(key+['genus'])[['lU','lD']].mean().reset_index()
def dev(Q):
    r=Q.merge(m,on=key,suffixes=('','_r')); r=r[r.genus!=r.genus_r]; return r.groupby(['asm','tagU','tagD','genus']).agg(lU=('lU','first'),lD=('lD','first'),rU=('lU_r','mean'),rD=('lD_r','mean')).reset_index().assign(dU=lambda x:x.lU-x.rU,dD=lambda x:x.lD-x.rD)
q=dev(P[P.kind=='TIGR02436']); gset=set(q.asm); b=dev(D[D.asm.isin(gset)]); cU,cD=b.groupby('asm').dU.median(),b.groupby('asm').dD.median()
q['cU']=q.dU-q.asm.map(cU);q['cD']=q.dD-q.asm.map(cD)
def boot(x,g,st=np.median,n=4000):
    z=[v.values for _,v in x.groupby(g)]; return np.percentile([st(np.concatenate([z[i] for i in rng.integers(0,len(z),len(z))])) for _ in range(n)],[2.5,97.5]).round(2)
print('upstream',len(q),q.cU.median().round(2),boot(q.cU,q.genus),wilcoxon(q.cU).pvalue,'downstream',q.cD.median().round(2),boot(q.cD,q.genus),wilcoxon(q.cD).pvalue)
T_=P[P.kind=='TIGR02436']; print('genomes',T_.asm.nunique(),'top genera',T_.genus.value_counts().head(6).to_dict()); 
for g_ in T_.genus.value_counts().index[:3]: v=T_[T_.genus!=g_]; print('without',g_,len(v),round(v['diff'].median(),2),wilcoxon(v['diff']).pvalue)
O=P[(P.kind=='other gene')&P.asm.isin(gset)]; from scipy.stats import mannwhitneyu; print('TIGR vs other gene',mannwhitneyu(T_['diff'],O['diff']).pvalue)
gm=T_.groupby('genus')['diff'].mean(); go=O.groupby('genus')['diff'].mean(); j=pd.concat([gm,go],axis=1,keys=['t','o']).dropna(); print('paired by genus',len(j),round((j.t-j.o).median(),2),wilcoxon(j.t-j.o).pvalue)
# share with >=10 fragments against genes of the same length in the same runs
I=pd.read_csv('.cache/runinfo.csv'); ok=I[I.pe&(I.n_cds>=3e4)&(I.overall>=50)&(I.sf>=.9)]; tot={}
for a_,r_ in ok.groupby('asm'):
    n=sum(pd.read_pickle(f'.cache/feat/{a_}.{x}.pkl')['genes'].n.values for x in r_.run); g_=R.genes(a_); l_=(g_.end-g_.start); s=(g_.kind=='CDS')&l_.between(240,480)&~g_['product'].str.contains('four helix bundle protein|S23 ribosomal'); tot[a_]=(n[s.values]>=10).mean()
A['exp']=A.asm.map(tot); A['hit']=A.nX>=10; d_=A.hit.astype(float)-A.exp; print('share >=10:',A.hit.mean().round(3),'expected from short genes',A.exp.mean().round(3),'diff CI',boot(d_,A.genus,np.mean)); 
ph=A.groupby('phylum').hit.agg(['sum','size']);print(ph.T.to_string()); print('deep: copies in genomes with coding frags >=2e5',A[A.asm.isin(ok[ok.n_cds>=2e5].asm)].hit.agg(['sum','size','mean']).to_dict())
print('non-same-strand among bridged set n/a; both by species',f1[(f1.flU>=5)&(f1.flD>=5)].asm.nunique() if 'asm' in f1 else f1[(f1.flU>=5)&(f1.flD>=5)].set.str.split('|').str[0].nunique())
print('strand libs',len(ok),'read pairs total',ok.reads.sum(),'coding frags median',ok.n_cds.median())
T_.sort_values('diff')[['asm','genus','U','D','tagU','tagD','nU','nD','du','ref','nref','diff','score']].to_csv('.cache/t_pairs.csv',index=False)

# ---- step 59
cp=pd.read_csv(STR_WORK+'/results/TIGR02436_copies.csv').drop_duplicates('assembly').set_index('assembly')
x=T_[T_.genus.isna()|T_.phylum.isna()][['asm','phylum','genus','U','D','diff']]; print(x.to_string()); aa=set(I.asm); print([(k,cp.organism.get(k),cp.phylum.get(k),cp.genus.get(k)) for k in aa if pd.isna(cp.genus.get(k)) or pd.isna(cp.phylum.get(k))])

# ---- step 60
s=open('code/nb.py').read(); s=s.replace("P=P[P.nref>=1]; P['diff']","P.drop(columns=['sum','size','own']).to_csv(R.C+'/pairs_all.csv',index=False); P=P[P.nref>=1]; P['diff']"); open('code/nb.py','w').write(s)
r=subprocess.run(['python','code/nb.py'],capture_output=True,text=True,cwd=WD); print(r.stdout[:900],r.stderr[-300:])
P0=pd.read_csv('.cache/pairs_all.csv')
for w in 'UD': P0['l'+w]=np.log2(P0['tpm'+w]+1)
D=P0[P0.kind=='direct']; m=D.groupby(key+['genus'])[['lU','lD']].mean().reset_index()
q=dev(P0[P0.kind=='TIGR02436']); b=dev(D[D.asm.isin(set(q.asm))]); cU,cD=b.groupby('asm').dU.median(),b.groupby('asm').dD.median(); q['cU']=q.dU-q.asm.map(cU);q['cD']=q.dD-q.asm.map(cD)
print('upstream',len(q),q.cU.median().round(2),boot(q.cU,q.genus),wilcoxon(q.cU).pvalue,'downstream',q.cD.median().round(2),boot(q.cD,q.genus),wilcoxon(q.cD).pvalue)
o_=dev(P0[(P0.kind=='other gene')&P0.asm.isin(set(q.asm))]); o_['cU']=o_.dU-o_.asm.map(cU);o_['cD']=o_.dD-o_.asm.map(cD); print('other gene: up',len(o_),round(o_.cU.median(),2),boot(o_.cU,o_.genus),'down',round(o_.cD.median(),2),boot(o_.cD,o_.genus))
print('mannwhitney up',mannwhitneyu(q.cU,o_.cU).pvalue,'down',mannwhitneyu(q.cD,o_.cD).pvalue)
q.to_csv('.cache/updown.csv',index=False)

# ---- step 61
print(open('code/hairpin.c').read()[:200])

# ---- step 63
rng=np.random.default_rng(5); A=pd.read_csv('.cache/all_copies.csv'); f1=pd.read_csv('.cache/f1.csv'); c1=pd.read_csv('.cache/c1.csv'); P=pd.read_csv('.cache/pairs.csv'); I=pd.read_csv('.cache/runinfo.csv')
P0=pd.read_csv('.cache/pairs_all.csv')
for w in 'UD': P0['l'+w]=np.log2(P0['tpm'+w]+1)
D=P0[P0.kind=='direct']; m=D.groupby(key+['genus'])[['lU','lD']].mean().reset_index()
q=dev(P0[P0.kind=='TIGR02436']); gset=set(q.asm); b=dev(D[D.asm.isin(gset)]); cU,cD=b.groupby('asm').dU.median(),b.groupby('asm').dD.median(); q['cU']=q.dU-q.asm.map(cU);q['cD']=q.dD-q.asm.map(cD); q['cd']=q.cD-q.cU
o_=dev(P0[(P0.kind=='other gene')&P0.asm.isin(gset)]); o_['cU']=o_.dU-o_.asm.map(cU);o_['cD']=o_.dD-o_.asm.map(cD)
for n_,v in(('TIGR',q),('other',o_)): print(n_,len(v),'up',round(v.cU.median(),2),boot(v.cU,v.genus),wilcoxon(v.cU).pvalue,'down',round(v.cD.median(),2),boot(v.cD,v.genus),wilcoxon(v.cD).pvalue)
print('MW up',mannwhitneyu(q.cU,o_.cU).pvalue,'down',mannwhitneyu(q.cD,o_.cD).pvalue)
T_=P[P.kind=='TIGR02436'];O=P[(P.kind=='other gene')&P.asm.isin(set(T_.asm))]; print('ratio TIGR vs other',mannwhitneyu(T_['diff'],O['diff']).pvalue,'genomes',T_.asm.nunique(),T_.genus.nunique())
gm=T_.groupby('genus')['diff'].mean(); go=O.groupby('genus')['diff'].mean(); j=pd.concat([gm,go],axis=1,keys=['t','o']).dropna(); print('genus paired',len(j),round((j.t-j.o).median(),2),wilcoxon(j.t-j.o).pvalue,'lower',int((j.t<j.o).sum()))
for g_ in T_.genus.value_counts().index[:3]: v=T_[T_.genus!=g_]; print('without',g_,len(v),round(v['diff'].median(),2),wilcoxon(v['diff']).pvalue)
ok=I[I.pe&(I.n_cds>=3e4)&(I.overall>=50)&(I.sf>=.9)]; tot={}
for a_,r_ in ok.groupby('asm'):
    n=sum(pd.read_pickle(f'.cache/feat/{a_}.{x}.pkl')['genes'].n.values for x in r_.run); g_=R.genes(a_); l_=(g_.end-g_.start); s=(g_.kind=='CDS')&l_.between(240,480)&~g_['product'].str.contains('four helix bundle protein|S23 ribosomal'); tot[a_]=(n[s.values]>=10).mean()
A['exp']=A.asm.map(tot); A['hit']=A.nX>=10; d_=A.hit.astype(float)-A.exp; print('share >=10:',A.hit.sum(),len(A),A.hit.mean().round(3),'expected',A.exp.mean().round(3),'diff',d_.mean().round(3),boot(d_,A.genus,np.mean))
print(A.groupby('phylum').hit.agg(['sum','size']).T.to_string()); s_=A[A.same&(A.phylum=='Bacteroidota')]; print('Bacteroidota same strand',s_.hit.sum(),len(s_)); print('same strand',A[A.same].hit.sum(),A.same.sum(),'not',A[~A.same].hit.sum(),(~A.same).sum())
E30=f1[(f1.flU>=5)&(f1.flD>=5)]; print('tested',len(E30),'species',E30.set.str.split('|').str[0].nunique(),'bridged',E30.both.sum(),'species bridged',E30[E30.both].set.str.split('|').str[0].nunique(),'genera',E30[E30.both].genus.nunique()); print(E30.groupby('phylum').both.agg(['sum','size']).T.to_string())
print('runs',len(ok),'pairs',ok.reads.sum(),'control n',c1[c1.set.isin(E30.set)].tag.nunique() if 'tag' in c1 else c1.set.isin(E30.set).sum())

# ---- step 66
import openpyxl
from openpyxl.styles import Font
org=cp.organism; out='results/rna_processing/'
cop=A.merge(f1.assign(asm=f1.set.str.split('|').str[0],tag=f1.set.str.split('|').str[1])[['asm','tag','brU','brD','dipU','dipD','flU','flD','both']],on=['asm','tag'],how='left'); cop['tested']=(cop.flU>=5)&(cop.flD>=5); cop['both']=cop.both.where(cop.tested)
cop=pd.DataFrame({'Assembly':cop.asm,'Organism':cop.asm.map(org),'Phylum':cop.phylum,'Genus':cop.genus,'Locus tag':cop.tag,'Neighbors on same strand':cop.same,'Hairpin score':cop.score,'Sense fragments':cop.nX,'Antisense fragments':cop.naX,'Expression percentile':cop.pct.round(3),'Tested for joining':cop.tested,'Fragments joining upstream gene':cop.brU,'Fragments joining downstream gene':cop.brD,'Joined to both':cop.both,'Lowest/flanking coverage, upstream':cop.dipU.round(3),'Lowest/flanking coverage, downstream':cop.dipD.round(3)})
nbt=T_.merge(q[['asm','tagU','tagD','cU','cD']],on=['asm','tagU','tagD'],how='left').sort_values('diff'); nbt=pd.DataFrame({'Assembly':nbt.asm,'Organism':nbt.asm.map(org),'Genus':nbt.genus,'Upstream gene':nbt.U.str.replace('%2c',','),'Downstream gene':nbt.D.str.replace('%2c',','),'Upstream tag':nbt.tagU,'Insertion tag':nbt.mid,'Downstream tag':nbt.tagD,'Hairpin score':nbt.score,'log2 down/up, with insertion':nbt.du.round(3),'log2 down/up, without (mean of genera)':nbt.ref.round(3),'Genera without':nbt.nref,'Difference':nbt['diff'].round(3),'Upstream gene, centered log2':nbt.cU.round(3),'Downstream gene, centered log2':nbt.cD.round(3)})
S0=set(ok.run); lib=pd.DataFrame({'Run':I.run,'Assembly':I.asm,'Organism':I.asm.map(org),'Paired':I.pe,'Read pairs or reads used':I.reads,'Mapped %':I.overall,'Coding fragments':I.n_cds.astype(int),'Sense share':I.sf.round(3),'Used in transcription and junction tests':I.run.isin(S0)})
geo=pd.read_csv('.cache/bt_geo.csv').set_index('acc').title; extra=[dict(Run=r,Assembly='GCF_000011065.1',Organism=org.get('GCF_000011065.1'),Note=('native' if r in mn else 'exonuclease treated')+', 5′-end library: '+geo[r]) for r in mn+pl]+[dict(Run='SRR26621744',Assembly='GCF_038630775.1',Organism='Cyanobacterium aponinum UTEX 3222',Note='junctions of near-identical copies')]
lib=pd.concat([lib,pd.DataFrame(extra)],ignore_index=True)
tb=te[te.group.isin(['family','neighbour'])][['tag','product','group','len','rna_n','ribo_n','te']].round(2).sort_values(['group','te']); tb.columns=['Locus tag','Product','Group','Length (bp)','RNA reads','Ribosome footprints','log2 footprints per transcript']
en=pd.DataFrame([dict(Gene=n_,**{'Native 5′ ends near stop':int(x.sm),'Treated 5′ ends near stop':int(x.sp),'Native 5′ ends in rest of gene':int(x.cm),'Treated 5′ ends in rest of gene':int(x.cp),'log2 native/treated, scaled':round(x.l2,2),'Share of ordinary genes with a lower value':round((h_.l2<x.l2).mean(),3)}) for n_,x in ((n_,dt[dt.tag==t_].iloc[0]) for t_,n_ in(('BT_RS01720','BT_0352'),('BT_RS06090','BT_1206')))])
caT=CA[['x0','len','orf','L','R','cross5','cross3']].copy(); caT.columns=['Start (0-based)','Element length','Strand','Gene to the left','Gene to the right','Fragments across 5′ edge','Fragments across 3′ edge']
sheets={'Copies':cop,'Neighbor pairs':nbt,'B theta 5 prime ends':en,'F johnsoniae profiling':tb,'C aponinum copies':caT,'Libraries':lib}
notes={'Copies':'All TIGR02436 copies in the 77 species with strand-specific paired-end RNA-seq that passed the filters.','Neighbor pairs':'The same two genes with and without an insertion between them, across species of a phylum.','B theta 5 prime ends':'RNA 5′ ends within 35 bases of the stop codon, native and exonuclease-treated libraries.','F johnsoniae profiling':'Family copies and their direct neighbors; antisense reads subtracted.','C aponinum copies':'Copies of the ~540 bp element with both conserved ends; fragments that cover at least 15 bases on each side of an edge.','Libraries':'Public sequencing runs used.'}
wb=openpyxl.Workbook(); w=wb.active; w.title='Read me'; w.append(['Sheet','Contents']); [w.append([a_,b_]) for a_,b_ in notes.items()]
for n_,d_ in sheets.items():
    w=wb.create_sheet(n_); w.append(list(d_.columns))
    for r_ in d_.astype(object).where(d_.notna(),None).values.tolist(): w.append([x.item() if hasattr(x,'item') else x for x in r_])
for w in wb:
    for c_ in w[1]: c_.font=Font(bold=True,name='Arial')
    w.freeze_panes='A2'
    for col in w.columns: w.column_dimensions[col[0].column_letter].width=min(46,max(len(str(x.value or '')) for x in col[:60])+2)
    for row in w.iter_rows():
        for c_ in row:
            if c_.data_type=='f': c_.data_type='s'
wb.save(out+'rna_processing_tables.xlsx'); print({n_:d_.shape for n_,d_ in sheets.items()}); print(en.T.to_string()); print(cop['Joined to both'].sum(),cop['Tested for joining'].sum()); print(((CA.cross5>=2)&(CA.cross3>=2)).sum(),len(CA)); print(lib.Run.nunique(),nbt.Organism.isna().sum(),lib.Organism.isna().sum())
b52=X['SRR24923264']['genes'].set_index('tag').n; print(b52[['BT_RS01725','BT_RS01720','BT_RS01715']].to_dict())
z,info=F.load('.cache/frag/GCF_000011065.1.SRR24923264.npz'); r0=q0; mk=z['c']==[str(x) for x in z['ref']].index(r0.seq); s9,e9=z['s'][mk],z['e'][mk]; rv=(z['r'][mk]==(r0.strand=='-')); br_=lambda p1,p2:int(((s9[rv]<=p1-10)&(e9[rv]>=p2+10)).sum()); print('min coverage inside -300..500',cv[(Wc>=-300)&(Wc<=500)].min())
