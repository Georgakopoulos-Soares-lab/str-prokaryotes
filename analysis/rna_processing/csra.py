"""runs stored with their alignments (reference = same sequence as RefSeq): read positions straight from the run. csra.py asm run contig"""
import sys,os,subprocess,json,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import rnalib as R
a,run,ctg=sys.argv[1:4]; sra=f'{R.C}/sra/{run}'; out=f'{R.C}/frag/{a}.{run}.npz'
if os.path.exists(out): sys.exit()
subprocess.run(['curl','-sf','--retry','4','-m','900','-o',sra,f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'],check=True)
P=subprocess.Popen(f"vdb-dump {sra} -T PRIMARY_ALIGNMENT -C REF_POS,REF_LEN,REF_ORIENTATION,MAPQ -f tab",shell=True,stdout=subprocess.PIPE,text=True)
import pandas as pd
d=pd.read_csv(P.stdout,sep='\t',header=None,names=['p','n','o','q']); tot=len(d); d=d[d.q>=10]; rv=d.o.astype(str).str.lower().eq('true').values
np.savez_compressed(out,c=np.zeros(len(d),np.int16),s=d.p.values.astype(np.int32),e=(d.p+d.n).values.astype(np.int32),r=rv,l=d.n.values.astype(np.int16),ref=np.array([ctg]),info=np.array(json.dumps(dict(run=run,asm=a,reads=tot,overall=100,pe=False))))
os.remove(sra); print(run,a,len(d),tot,rv.mean(),flush=True)
