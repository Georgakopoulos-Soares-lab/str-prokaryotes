import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,os,subprocess,shutil,gzip,collections,re,json,pandas as pd,numpy as np,mappy
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,STR_WORK+'/str-prokaryotes/src'); import sra
FD,RL=os.environ['FASTQ_DUMP'],os.environ['READLOCI']
s=''.join(l.strip() for l in gzip.open(STR_WORK+'/outcome/tuberculosis/GCF_000195955.2_ASM19595v2_genomic.fna.gz','rt') if l[0]!='>'); F=300; g=s[778989-F:779487+F]
open(STR_WORK+'/outcome/tuberculosis/b.fa','w').write('>r\n'+g+'\n')
def one(j):
    run,name=j; f=(STR_WORK+'/outcome/tuberculosis/o/')+run+'.json'
    if os.path.exists(f): return
    d=(STR_WORK+'/outcome/tmp/tb_')+run; os.makedirs(d,exist_ok=True)
    try:
        with sra.local(run) as src: subprocess.run(f'"{FD}" --split-spot --fasta 0 -Z {src} 2>/dev/null | "{RL}" {STR_WORK}/outcome/isolates/loci_sa.tsv 4e9 {d}/x {STR_WORK}/outcome/tuberculosis/b.fa 200000',shell=True,capture_output=True,timeout=1500)
        a=mappy.Aligner(seq=g,preset='sr',k=11,w=3); cov=np.zeros(len(g),int); V=collections.Counter(); n=0
        for l in open(d+'/x.reads.fa'):
            if l[0]=='>': continue
            q=l.strip(); h=next((h for h in a.map(q,cs=True) if h.is_primary),None)
            if not h or h.mlen<40: continue
            n+=1; cov[h.r_st:h.r_en]+=1; p=h.r_st
            for o,v in re.findall(r'(:|\*|\+|-)(\d+|[a-z]+)',h.cs):
                if o==':': p+=int(v); continue
                if o=='*': V[(p-F+1,'*'+v)]+=1; p+=1
                else:
                    # left-align
                    k=p; w=v.upper()
                    while k>0 and g[k-1]==w[-1]: w=w[-1]+w[:-1]; k-=1
                    V[(k-F+1,o+w)]+=1
                    if o=='-': p+=len(v)
        json.dump(dict(run=run,name=name,reads=n,cov=int(np.median(cov[F:-F])),v=[(p,o,c,round(c/max(1,cov[max(0,p+F-2)]),3)) for (p,o),c in V.items() if -30<p<500 and c>=3 and c/max(1,cov[max(0,p+F-2)])>=.03]),open(f,'w')); print(run,name,n,flush=True)
    except Exception as e: print(run,repr(e)[:200],flush=True)
    finally: shutil.rmtree(d,ignore_errors=True)
if __name__=='__main__':
    d=pd.read_pickle(STR_WORK+'/outcome/isolates/tb.pkl'); J=[]
    for _,r in d.iterrows():
        x=json.loads(r.jattr); J.append((r.acc,str(r.biosample) if r.bioproject=='PRJEB47429' else x.get('isolate_sam_ss_dpl100',['?'])[0]))
    J.sort(key=lambda x:x[0][:3]!='ERR'); print(len(J))
    with ProcessPoolExecutor(3) as e: list(e.map(one,J))
    print('DONE')
