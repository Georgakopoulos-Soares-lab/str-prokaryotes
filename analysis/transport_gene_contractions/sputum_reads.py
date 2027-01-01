# reads one part (probe) or enough (full) of every sputum run and counts the repeat lengths: python sputum_reads.py probe|full jobs [runs file]
import sys,os,subprocess,numpy as np,pandas as pd,time
from concurrent.futures import ThreadPoolExecutor
W=os.environ.get('WORKDIR','.').rstrip('/')+'/'; FD,RL=os.environ['FASTQ_DUMP'],os.environ['READLOCI']; U='https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}'
def one(a):
    r,mode,mx,to=a; f=f'{W}spt/{mode}/{r}.npz'; t=f[:-4]
    if os.path.exists(f): return 1
    p=subprocess.Popen(f'"{FD}" --split-spot --fasta 0 -Z {U.format(r)} 2>/dev/null | "{RL}" {W}lab/loci.tsv {mx} {t}',shell=True,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,start_new_session=True)
    try: q=p.communicate(timeout=to)[0].split()
    except subprocess.TimeoutExpired: os.killpg(p.pid,9); p.wait(); q=[]   # both programs of the pipe
    if not q or float(q[1])<=0: return 0
    h=np.fromfile(t+'.loci',np.uint32).reshape(-1,14)[:,2:10]; np.savez_compressed(f,counts=h,bases=float(q[1])); os.remove(t+'.loci'); os.remove(t+'.kmers'); return 1
if __name__=='__main__':
    mode,jobs=sys.argv[1],int(sys.argv[2]); os.makedirs(W+'spt/'+mode,exist_ok=True)
    if mode=='probe':
        s=pd.read_pickle(W+'spt.pkl'); s=s[(s.platform=='ILLUMINA')&s.assay_type.isin(['WGS','OTHER','Metagenomic','WGA'])&(s.mbases>100)]
        P1='PRJEB52317 PRJNA861321 PRJNA516870 PRJNA1057503 PRJNA419524 PRJEB111121 PRJNA1178822 PRJEB32062 PRJNA316056 PRJNA316588 PRJNA1182815 PRJEB65368 PRJNA595703 PRJNA590225 PRJNA982297'.split(); s=s[s.bioproject.isin(P1)]; s=s[~s.sample_name.astype(str).str.contains('plaque|naso|saliva|stool',case=False)]; s['o']=s.bioproject.map(P1.index)>11
        s=s.sample(frac=1,random_state=1).sort_values('o',kind='stable'); s.to_pickle(W+'spt/sel.pkl'); T=[(r,mode,8e7,400) for r in s.acc]
    else: T=[(l.split()[0],mode,l.split()[1],3000) for l in open(W+sys.argv[3])]
    t=time.time(); n=0
    with ThreadPoolExecutor(jobs) as ex:
        for i,x in enumerate(ex.map(one,T)):
            n+=x
            if i%25==24: print(i+1,n,round(time.time()-t),flush=True)
    print('DONE',n)
