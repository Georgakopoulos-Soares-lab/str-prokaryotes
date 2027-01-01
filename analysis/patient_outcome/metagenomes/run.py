import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,os,subprocess,shutil,time,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,STR_WORK+'/str-prokaryotes/src'); import sra
FD=os.environ['FASTQ_DUMP']; os.makedirs(STR_WORK+'/outcome/metagenomes/out',exist_ok=True)
def one(j):
    run,g,mx=j; f=f'{STR_WORK}/outcome/metagenomes/out/{run}.npz'
    if os.path.exists(f): return
    x=f'{STR_WORK}/outcome/tmp/mg_{run}'
    try:
        with sra.local(run) as src: q=subprocess.run(f'"{FD}" --split-spot --fasta 0 -Z {src} 2>/dev/null | {STR_WORK}/outcome/metagenomes/mload2 {STR_WORK}/outcome/metagenomes/{g}.tsv {mx} {x}',shell=True,capture_output=True,text=True,timeout=3000).stdout.split()
        h=np.fromfile(x+'.loci',np.uint32).reshape(-1,40); i,k=np.nonzero(h); np.savez_compressed(f,i=i.astype(np.int32),k=k.astype(np.uint8),c=h[i,k],reads=int(q[0]),bases=float(q[1]))
    except Exception as e: print(run,repr(e)[:200],flush=True)
    finally:
        for e in('.loci','.kmers'):
            if os.path.exists(x+e): os.remove(x+e)
if __name__=='__main__':
    b,g,mx,n=sys.argv[1:5]; d=pd.read_pickle(STR_WORK+'/outcome/isolates/mg.pkl'); d=d[d.bioproject.isin(b.split(','))].sort_values('mbases',ascending=False); J=[(a,g,mx) for a in d.acc]; t=time.time(); print(len(J))
    with ProcessPoolExecutor(int(n)) as ex:
        for i,_ in enumerate(ex.map(one,J)):
            if i%10==9: print(i+1,round(time.time()-t),flush=True)
    print('DONE',b)
