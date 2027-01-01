"""Tests the ompK36 duplication and OmpK35 in K. pneumoniae isolates that were not used before because they have no public assembly (Supplementary Fig. 30c,d, Supplementary Data 20)

A complete program: python 45_porins_in_isolates_with_only_reads.py WORK_FOLDER [number of isolates, for a trial | check]
These isolates have an Illumina run and recorded susceptibility at NCBI Pathogen Detection (PDG000000012.2621) but no GenBank assembly. For each, reads that share a
31-mer with ompK35 or ompK36 (500 bp on either side included) are taken from the run (Sequence Read Archive, Open Data copy at Amazon), assembled with SPAdes, and read
with the functions of script 42. Carbapenemase genes and susceptibility are those recorded at NCBI. Needs mappy, Biopython, fastq-dump (FASTQ_DUMP), SPAdes 4.0.0 (SPADES) and src/readloci.c (READLOCI); each variable gives a path.
"""
import sys,os,re,shutil,subprocess,time,pickle,collections,importlib.util,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
W=sys.argv[1]; os.makedirs(W,exist_ok=True); FD,SK,RL=os.environ.get('FASTQ_DUMP','fastq-dump'),os.environ.get('SPADES','spades.py'),os.environ.get('READLOCI','readloci')
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','src')); import sra
a=sys.argv; sys.argv=[a[0],W]; s=importlib.util.spec_from_file_location('porins',os.path.join(os.path.dirname(os.path.abspath(__file__)),'42_read_ompk35.py')); p=importlib.util.module_from_spec(s); s.loader.exec_module(p); sys.argv=a
NEED=2500   # stop after this many reads of the two genes (about 100-fold)
def one(j):
    acc,run=j; d=f'{W}/{run}'; os.makedirs(d,exist_ok=True)
    if p.REF is None: p.REF=p.load_ref()
    open(d+'/baits.fa','w').write(''.join(f'>{n}\n{p.REF[n][0]}\n' for n in ('ompK35','ompK36')))
    with sra.local(run) as src: q=subprocess.run(f'"{FD}" --split-spot --fasta 0 -Z {src} 2>/dev/null | "{RL}" /dev/null 1e12 {d}/x {d}/baits.fa {NEED}',shell=True,capture_output=True,text=True,timeout=900).stdout.split()
    r=[acc,run,int(q[0]),int(q[2])]; os.rename(d+'/x.reads.fa',d+'/r.fa'); [os.remove(f'{d}/{x}') for x in ('x.loci','x.kmers','baits.fa')]
    subprocess.run([SK,'--isolate','--only-assembler','-s',d+'/r.fa','-o',d+'/s','-t','1','-m','8'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); g=d+'/s/contigs.fasta'; txt=open(g).read() if os.path.exists(g) else ''; shutil.rmtree(d+'/s',ignore_errors=True)
    open(d+'/c.fa','w').write(txt); c=p.fa(txt)
    res=[]
    if c:
        import mappy; al=mappy.Aligner(d+'/c.fa',preset='asm10',best_n=20)
        for n in ('ompK35','ompK36'): res+=list(p.gene(al,c,*p.REF[n]))
    else: res=['not_found','','']*2
    os.remove(d+'/r.fa'); return r+[len(c)]+res
def table():
    f=W+'/metadata.tsv'
    if not os.path.exists(f): p.table('metadata.tsv',f'AMR/{p.V}.amr.metadata.tsv')
    d=pd.read_csv(f,sep='\t',dtype=str,low_memory=False,na_values=['NULL']); c=pd.read_csv(p.table('clusters.tsv',f'Clusters/{p.V}.reference_target.cluster_list.tsv'),sep='\t',dtype=str)
    d=d[d.AST_phenotypes.notna()&d.scientific_name.str.startswith('Klebsiella pneumoniae',na=False)&d.asm_acc.isna()&d.Run.notna()].drop_duplicates('biosample_acc').set_index('biosample_acc'); g=d.AMR_genotypes.fillna('')
    o=pd.DataFrame(index=d.index.rename('biosample')); o['run'],o['project'],o['cluster']=d.Run.str.split(',').str[0],d.bioproject_acc,d.target_acc.map(dict(zip(c.target_acc,c.PDS_acc))); o['collection_date'],o['country']=d.collection_date,d.geo_loc_name
    o['carbapenemase']=g.map(p.cls).map(lambda c:'none' if not c else 'several' if len(c)>1 else next(iter(c)))
    o['OmpK35_truncated_AMRFinderPlus']=g.str.contains(r'ompK35_[A-Z]\d+\w*?(?:fsTer\d+|Ter\d*)=POINT'); o['duplication_AMRFinderPlus']=g.str.contains(r'ompK36_(?:D135DGD|T136TDT|D135DD)=POINT')
    o['porin_mutations_AMRFinderPlus']=g.str.findall(r'(ompK3[56]_[^=,]+)=POINT').str.join(' ')
    for k in ('meropenem','imipenem','cefepime','ceftazidime','trimethoprim-sulfamethoxazole','amikacin','gentamicin'):
        x=d.AST_phenotypes.str.extract('(?:^|,)'+re.escape(k)+'=([^,]+)')[0]; o[k.replace('-','_')]=x.map({'R':1,'NS':1,'S':0,'I':0,'SDD':0}).astype('Int64')
    return o
def check(n=60):   # the same reading in isolates whose state is known from their assembly: writes check.csv
    k=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','7_Intermediate_files','ompk35','isolates.csv.gz')).set_index('assembly'); table(); d=pd.read_csv(W+'/metadata.tsv',sep='\t',dtype=str,low_memory=False,na_values=['NULL']); d=d[d.asm_acc.isin(k.index)&d.Run.notna()&(d.Platform=='ILLUMINA')].drop_duplicates('asm_acc').set_index('asm_acc'); k=k[k.index.isin(d.index)&(k.OmpK35!='unclear')]; k=pd.concat([g.sample(min(n//3,len(g)),random_state=1) for g in (k[k.duplication],k[~k.duplication&(k.OmpK35=='lost')],k[~k.duplication&(k.OmpK35=='intact')])]); p.load_ref()
    with ProcessPoolExecutor(int(os.environ.get('JOBS','4'))) as ex: t=pd.DataFrame(list(ex.map(one,[(a,d.Run[a].split(',')[0]) for a in k.index])),columns='assembly run reads_searched reads_used contigs ompK35_gene q35 ompK35_residues_or_span ompK36_gene q36 ompK36_residues_or_span'.split()).set_index('assembly')
    t['OmpK35_truncated_AMRFinderPlus']=k.OmpK35_truncated_AMRFinderPlus; t['OmpK35_from_reads']=t.apply(p.state35,axis=1); t['OmpK35_from_assembly']=k.OmpK35; t['loop3_from_reads']=t.q36.map(p.loop3); t['duplication_from_reads']=t.loop3_from_reads.isin(['GGDGDT','GGDTDT','GGDDT']); t['duplication_from_assembly']=k.duplication; t.drop(columns=['q35','q36']).to_csv(W+'/check.csv'); print(pd.crosstab(t.OmpK35_from_assembly,t.OmpK35_from_reads)); print(pd.crosstab(t.duplication_from_assembly,t.duplication_from_reads)); print('DONE')
if __name__=='__main__' and sys.argv[2:3]==['check']: check()
elif __name__=='__main__':
    o=table(); p.load_ref(); J=list(o.run.items()); J=J[:int(sys.argv[2])] if len(sys.argv)>2 else J; P=W+'/read.pkl'; done=pickle.load(open(P,'rb')) if os.path.exists(P) else {}; todo=[j for j in J if j[0] not in done]; print(len(J),'isolates',len(todo),'to do',flush=True); t=time.time()
    with ProcessPoolExecutor(int(os.environ.get('JOBS','4'))) as ex:
        for i,r in enumerate(ex.map(one,todo)):
            done[r[0]]=r
            if i%10==9: pickle.dump(done,open(P,'wb')); print(i+1,round(time.time()-t),flush=True)
    pickle.dump(done,open(P,'wb')); t=pd.DataFrame([done[j[0]] for j in J if j[0] in done],columns='biosample run reads_searched reads_used contigs ompK35_gene q35 ompK35_residues_or_span ompK36_gene q36 ompK36_residues_or_span'.split()).drop(columns='run').set_index('biosample'); o=t.join(o)
    o['OmpK35'],o['OmpK36'],o['ompK36_loop3_residues']=o.apply(p.state35,axis=1),o.apply(p.state36,axis=1),o.q36.map(p.loop3); o['duplication']=o.duplication_AMRFinderPlus|o.ompK36_loop3_residues.isin(['GGDGDT','GGDTDT','GGDDT'])
    o.drop(columns=['q35','q36']).to_csv(W+'/isolates_reads.csv.gz'); print(pd.crosstab(o.OmpK35,[o.duplication,o.duplication_AMRFinderPlus]).to_string()); print('DONE',flush=True)
