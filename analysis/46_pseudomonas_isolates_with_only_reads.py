"""Do the same repeats contract in P. aeruginosa isolates that were not used before because they exist only as raw reads? (Supplementary Fig. 30e-g, Supplementary Data 20)

A complete program: python 46_pseudomonas_isolates_with_only_reads.py select|scan WORK_FOLDER [data folder] [number of isolates, for a trial]
select  downloads the metadata tables of the Sequence Read Archive (SRA, Open Data at Amazon, 14 GB, not kept) and lists Illumina genome runs of P. aeruginosa whose BioSample has no
        assembly in NCBI Pathogen Detection and was not among the genomes of script 32, from chronic lung infection and from other infections or the environment. Laboratory
        experiments are left out. At most 400 isolates per project are drawn for the comparison group. Writes selected.csv.gz.
scan    reads each run until 110 million bases are read (about 17-fold) and counts, for each of the 2,181 runs of five G or C in PAO1 genes, the length in every read that spans it;
        also samples 31-mers to compare isolates. Needs fastq-dump (FASTQ_DUMP) and src/readloci.c (READLOCI). About two hours on four cores. Writes scan/<run>.npz. Can be restarted.
"""
import sys,os,re,json,subprocess,time,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
MODE,W=sys.argv[1:3]; A=sys.argv[3] if len(sys.argv)>3 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); os.makedirs(W+'/scan',exist_ok=True)
S16=A+'/3_Supplementary_Data/Supplementary_Data_16_clinical_contractions.xlsx'; FD,RL=os.environ.get('FASTQ_DUMP','fastq-dump'),os.environ.get('READLOCI','readloci')
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','src')); import sra
M='https://sra-pub-metadata-us-east-1.s3.amazonaws.com/'; PD='https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Pseudomonas_aeruginosa/PDG000000036.1875/AMR/PDG000000036.1875.amr.metadata.tsv'
def metadata():
    f=W+'/sra_pseudomonas.pkl'
    if os.path.exists(f): return pd.read_pickle(f)
    import pyarrow.parquet as pq,pyarrow.compute as pc
    K=re.findall(r'<Key>(.*?)</Key>',subprocess.run(['curl','-sf',M+'?list-type=2&prefix=sra/metadata/'],capture_output=True,text=True,check=True).stdout); out=[]
    for k in K:
        t=W+'/part.parquet'; subprocess.run(['curl','-sf','-o',t,M+k],check=True); q=pq.ParquetFile(t)
        for g in range(q.num_row_groups): x=q.read_row_group(g,columns=['acc','biosample','bioproject','organism','platform','assay_type','librarysource','mbases','jattr']); out.append(x.filter(pc.starts_with(x['organism'],'Pseudomonas aeruginosa')).to_pandas())
        os.remove(t)
    d=pd.concat(out); d.to_pickle(f); return d
def attr(j,k):
    try: d=json.loads(j)
    except Exception: return ''
    return '; '.join(str(x) for a,b in d.items() if a.startswith(k) for x in (b if isinstance(b,list) else [b])).lower()
def select():
    d=metadata(); d=d[(d.platform=='ILLUMINA')&d.assay_type.isin(['WGS','WGA','OTHER'])&(d.librarysource=='GENOMIC')&(d.mbases.astype(float)>100)&d.biosample.notna()].sort_values('acc').drop_duplicates('biosample')
    f=W+'/pd.tsv'
    if not os.path.exists(f): subprocess.run(['curl','-sf','-o',f,PD],check=True)
    m=pd.read_csv(f,sep='\t',dtype=str,usecols=['asm_acc','biosample_acc'],na_values=['NULL']); used=set(m[m.asm_acc.notna()].biosample_acc)|set(pd.read_excel(S16,sheet_name='P aeruginosa genomes').biosample); d=d[~d.biosample.isin(used)]
    j=d.jattr.fillna('').str.lower(); s=d.jattr.map(lambda x:attr(x,'isolation_source')+' '+attr(x,'tissue')); non=j.str.contains(r'non[- _]?(?:cf|cystic)|without cystic|no cystic')
    cf=j.str.contains(r'cystic fibrosis|\bcf\b|mucoviscid|cystic_fibrosis')&~non; br=j.str.contains(r'bronchiectasis|\bcopd\b|chronic obstructive')&~cf
    ac=s.str.contains(r'blood|urin|wound|\bear\b|eye|cornea|burn|abscess|tissue|pus|bile|peritone|csf|skin|catheter|bone')&~s.str.contains('environ|sink|water'); en=s.str.contains(r'environ|sink|water|soil|river|plant|sewage|drain\b')
    d['source']=np.where(cf,'cystic fibrosis',np.where(br,'bronchiectasis or COPD',np.where(ac,'other infections',np.where(en,'environment',''))))
    lab=j.str.contains(r'evol|in vitro|biofilm|monoculture|co-culture|medium|\bday \d|population|mutant|knock|\bpa14\b|\bpao1\b|adapted|passag|synthetic|phage-resist|treated'); print('laboratory experiments left out',(lab&(d.source!='')).sum()); d=d[(d.source!='')&~lab]
    ch=d.source.isin(['cystic fibrosis','bronchiectasis or COPD']); o=d[~ch].sample(frac=1,random_state=1).groupby('bioproject').head(400); d=pd.concat([d[ch],o]).sample(frac=1,random_state=2).rename(columns={'acc':'run'})[['run','biosample','bioproject','source','mbases']]; d.to_csv(W+'/selected.csv.gz',index=False)
    print(d.groupby('source').agg(isolates=('run','size'),projects=('bioproject','nunique')).to_string())
def scan():
    b=pd.read_csv(A+'/7_Intermediate_files/clinical/repeats_PAO1.csv.gz'); g=pd.read_excel(S16,sheet_name='P aeruginosa gene repeats'); b=b[b.s.isin(g.position)&(b.k==1)&b.u.isin(['G','C'])&(b['mode']==5)]; L=W+'/loci.tsv'; b[['s','left_flank','u','right_flank']].to_csv(L,sep='\t',header=False,index=False)
    d=pd.read_csv(W+'/selected.csv.gz'); d['o']=~d.source.isin(['cystic fibrosis','bronchiectasis or COPD']); d=d.sort_values('o',kind='stable')   # chronic infection first, otherwise in random order
    d=d.head(int(sys.argv[4])) if len(sys.argv)>4 else d
    def one(run):
        f=f'{W}/scan/{run}.npz'
        if os.path.exists(f): return 1
        t=f'{W}/scan/{run}'
        for _ in range(2):
            try:
                with sra.local(run) as src: q=subprocess.run(f'"{FD}" --split-spot --fasta 0 -Z {src} 2>/dev/null | "{RL}" {L} 1.1e8 {t}',shell=True,capture_output=True,text=True,timeout=400).stdout.split()
            except subprocess.TimeoutExpired: q=[]
            if q and float(q[1])>0: break
        else: return 0
        h=np.fromfile(t+'.loci',np.uint32).reshape(-1,14)[:,2:10].clip(0,65535).astype(np.uint16); k=np.fromfile(t+'.kmers',np.uint64).reshape(-1,2); m=np.median(k[:,1]) if len(k) else 0; k=np.sort(k[k[:,1]>=max(3,m/5),0])
        np.savez_compressed(f,counts=h,kmers=k,bases=float(q[1])); os.remove(t+'.loci'); os.remove(t+'.kmers'); return 1
    t=time.time(); n=0; print(len(d),'isolates',flush=True)
    with ThreadPoolExecutor(int(os.environ.get('JOBS','6'))) as ex:
        for i,x in enumerate(ex.map(one,d.run)):
            n+=x
            if i%50==49: print(i+1,n,round(time.time()-t),flush=True)
    print('DONE',n,flush=True)
{'select':select,'scan':scan}[MODE]()
