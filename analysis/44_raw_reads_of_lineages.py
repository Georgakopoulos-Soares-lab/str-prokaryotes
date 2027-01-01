"""Do raw reads show the repeat changes found in assemblies? One isolate per independent origin (Supplementary Fig. 30a,b, Supplementary Data 20)

A complete program: python 44_raw_reads_of_lineages.py WORK_FOLDER [data folder] [number of jobs, for a trial]
For every independent origin of a change in mexB, pirA, mucA, mtrC, adeN, acrR and ompK36, and for 40 random isolates per gene with the usual sequence, it
reads the public Illumina run of the isolate from the Sequence Read Archive (Open Data copy at Amazon) until 30 reads contain the repeat between exact flanks,
and counts the repeat length in each. Runs come from the isolate tables of NCBI Pathogen Detection (0.4 GB). Up to four isolates are tried per origin.
It needs fastq-dump of the SRA Toolkit (3.4.1; set FASTQ_DUMP to its path). About an hour; it can be restarted.
"""
import sys,os,re,shutil,subprocess,collections,json,time,pickle,random,threading,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import sparse
from scipy.sparse.csgraph import connected_components
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','src')); import sra
W=sys.argv[1]; A=sys.argv[2] if len(sys.argv)>2 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); C=A+'/7_Intermediate_files/clinical/'
FD=os.environ.get('FASTQ_DUMP','fastq-dump'); PD='https://ftp.ncbi.nlm.nih.gov/pathogen/Results/'
TAB={'pa':'Pseudomonas_aeruginosa/PDG000000036.1875/AMR/PDG000000036.1875','ng':'Neisseria_gonorrhoeae/PDG000000032.738/AMR/PDG000000032.738','ab':'Acinetobacter/PDG000000010.2041/AMR/PDG000000010.2041','kp':'Klebsiella/PDG000000012.2621/AMR/PDG000000012.2621'}
rc=lambda s:s[::-1].translate(str.maketrans('ACGT[]','TGCA]['))
os.makedirs(W,exist_ok=True); NEED,NCTL=30,40

def table(k):
    f=f'{W}/{k}.tsv'
    if not os.path.exists(f): subprocess.run(['curl','-sf','-o',f+'.part',PD+TAB[k]+'.amr.metadata.tsv'],check=True); os.rename(f+'.part',f)
    d=pd.read_csv(f,sep='\t',dtype=str,usecols=['asm_acc','biosample_acc','Run','Platform'],na_values=['NULL']); al=d[d.asm_acc.notna()].drop_duplicates('asm_acc').set_index('asm_acc').biosample_acc.to_dict(); d=d[d.asm_acc.notna()&d.Run.notna()&(d.Platform=='ILLUMINA')]
    r=d.drop_duplicates('asm_acc').set_index('asm_acc').Run.str.split(',').str[0].to_dict()
    if not os.path.exists(W+'/sra_runs.csv.gz') and os.path.exists(A+'/7_Intermediate_files/reads/sra_runs.csv.gz'): shutil.copy(A+'/7_Intermediate_files/reads/sra_runs.csv.gz',W)
    if os.path.exists(W+'/sra_runs.csv.gz'):   # BioSample to Illumina run, from the metadata tables of the archive (those that script 46 reads; the result is kept in 7_Intermediate_files/reads), for isolates without a run in the isolate table
        m=pd.read_csv(W+'/sra_runs.csv.gz').drop_duplicates('biosample').set_index('biosample').run.to_dict(); r.update({a:m[b] for a,b in al.items() if a not in r and b in m})
    return r
def comps(ch,NB,k=5):   # changed genomes share an origin if one is among the five closest genomes of the other
    I=np.where(ch)[0]; nb=NB[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I))
    return I,connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False)[1]
def pattern(l,u,r):
    return re.compile(f'{l}((?:{u}){{2,20}}){r}'.encode()),re.compile(f'{rc(r)}((?:{rc(u)}){{2,20}}){rc(l)}'.encode()),len(u)
# loop 3 of OmpK36: PEF[GGDT]YGS; third positions of the flanking codons may differ between clones
LOOP=(re.compile(b'CC[ACGT]GA[AG]TT[CT](GG[ACGT]GG[ACGT](?:[ACGT]{3}){2,6}?)TA[CT]GG[ACGT](?=TC|AG|AC)'),re.compile(b'(?<=GA|CT|GT)[ACGT]CC[AG]TA((?:[ACGT]{3}){2,6}?[ACGT]CC[ACGT]CC)[AG]AA[CT]TC[ACGT]GG'),3)
def jobs():
    J=[]; rng=np.random.default_rng(7)
    def add(gene,ids,runs,w,change,usual,NB,pat):
        I,o=comps(change,NB); by=collections.defaultdict(list); [by[x].append(i) for x,i in zip(o,I)]; have=np.array([a in runs for a in ids])
        for x,v in sorted(by.items()):
            c=[i for i in v if have[i]]; c=[c[i] for i in rng.permutation(len(c))[:4]]; J.append((gene,'change',int(x),len(v),[(ids[i],runs[ids[i]],int(w[i])) for i in c],pat))
        for n,i in enumerate(rng.choice(np.where(usual&have)[0],NCTL,replace=False)): J.append((gene,'usual',n,1,[(ids[i],runs[ids[i]],int(w[i]))],pat))
        print(gene,'origins',len(by),'with a run',sum(1 for j in J if j[0]==gene and j[1]=='change' and j[4]),flush=True)
    for sp,k,f,S in (('P_aeruginosa','pa','repeats_PAO1',(('mexB',473785,-1),('pirA',1019499,-1),('mucA',832338,-1))),('N_gonorrhoeae','ng','repeats_FA1090',(('mtrC',1327196,-2),))):
        z=np.load(C+f'repeat_lengths_{sp}.npz'); b=pd.read_csv(C+f+'.csv.gz'); runs=table(k); ids=z['assembly']
        for g,s,d in S:
            j=b.index[b.s==s][0]; q=b.loc[j]; w=z['lengths'][:,j].astype(int); m=q['mode']; add(g,ids,runs,w,w==m+d,w==m,z['neighbors'],pattern(q.left_flank,q.u,q.right_flank))
    for sp,k,g,s,l,u,r in (('A_baumannii','ab','adeN',2240155,'TTATCGCCGTGAAATG','T','AAAGATATCT'),('K_pneumoniae','kp','acrR',1245828,'GCTGCGGGTGTAACGA','G','CTATCTACTG')):
        z=np.load(C+f'repeat_lengths_{sp}.npz'); j=np.where(z['position']==s)[0][0]; w=z['lengths'][:,j].astype(int); runs=table(k); add(g,z['assembly'],runs,w,(w<250)&(w!=6),w==6,z['neighbors'],pattern(l,u,r))
        if k=='kp': q=z['loop3']; v=np.array([{'none':12,'GD':18,'TD':18,'D':15}.get(x,0) for x in q]); add('ompK36',z['assembly'],runs,v,np.isin(q,['GD','TD','D']),q=='none',z['neighbors'],LOOP)
    return J
def count(run,pat,need=NEED,limit=240):
    with sra.local(run) as src: return count_(src,pat,need,limit)
def count_(src,pat,need,limit):
    """Length of the repeat in every read that spans it; for ompK36 also the sequence of the loop. grep keeps the reads that hold a flank, which is faster"""
    f,r,_=pat; n=collections.Counter(); t0=time.time(); keep='CC.GA[AG]TT[CT]GG.GG|CC.CC[AG]AA[CT]TC.GG' if pat is LOOP else f.pattern.decode().split('(')[0]+'|'+r.pattern.decode().rsplit(')',1)[1]
    d=subprocess.Popen([FD,'--split-spot','--fasta','0','-Z',src],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL); p=subprocess.Popen(['grep','-aE','--line-buffered',keep],stdin=d.stdout,stdout=subprocess.PIPE,env={**os.environ,'LC_ALL':'C'}); d.stdout.close(); nb=0
    stop=threading.Timer(limit,d.kill); stop.start()
    for t in p.stdout:
        nb+=len(t)
        for m in f.finditer(t): n[m[1].decode()]+=1
        for m in r.finditer(t): n[rc(m[1].decode())]+=1
        if sum(n.values())>=need: break
    stop.cancel(); d.kill(); p.kill(); d.wait(); p.wait(); return dict(n),nb
def one(j):
    g,kind,o,size,cand,pat=j; last=None
    for a,run,L in cand:
        for _ in range(2):
            n,nb=count(run,pat)
            if nb: break
            time.sleep(3)
        if sum(n.values())>=5: return g,kind,o,size,a,run,L,n,nb
        last=(g,kind,o,size,a,run,L,n,nb)
    return last or (g,kind,o,size,None,None,None,{},0)
if __name__=='__main__':
    J=jobs(); random.Random(1).shuffle(J); J=J[:int(sys.argv[3])] if len(sys.argv)>3 else J; P=W+'/lineage_reads.pkl'; done=pickle.load(open(P,'rb')) if os.path.exists(P) else {}
    todo=[j for j in J if j[:3] not in done]; print(len(J),'jobs',len(todo),'to do',flush=True); t=time.time()
    with ThreadPoolExecutor(int(os.environ.get('JOBS','8'))) as ex:
        for i,x in enumerate(ex.map(one,todo)):
            done[x[:3]]=x
            if i%20==19: pickle.dump(done,open(P,'wb')); print(i+1,round(time.time()-t),flush=True)
    pickle.dump(done,open(P,'wb')); print('DONE',flush=True)
