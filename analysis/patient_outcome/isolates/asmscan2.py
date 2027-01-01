import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import pandas as pd,numpy as np,subprocess,os,zipfile,sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,STR_WORK+'/outcome/h_pylori')
c=pd.read_csv(STR_WORK+'/outcome/isolates/cohort.csv'); c=c[c['first']==True]; a=pd.read_csv(STR_WORK+'/outcome/isolates/asm.csv'); a=a[~a.tech.fillna('').str.fullmatch(r'(?i)(oxford )?nanopore.*|minion|gridion')]
a['gcf']=a.asm.str.startswith('GCF'); a=a.sort_values(['gcf','n50'],ascending=False).drop_duplicates('biosample'); c=c.merge(a[['asm','biosample','tech','n50']],on='biosample').drop_duplicates('biosample'); 
E4=np.full(256,4,np.uint8)
for i,x in enumerate('ACGT'): E4[ord(x)]=i
P4=(4**np.arange(15,-1,-1)).astype(np.uint64)
def km(s,k):
    x=E4[np.frombuffer(s,np.uint8)]; v=np.zeros(len(x)-k+1,np.uint64); r=v.copy(); bad=np.zeros(len(v),bool)
    for i in range(k): y=x[i:i+len(v)]; bad|=y>3; v=v*np.uint64(4)+(y&3).astype(np.uint64); r=r+((3-(y&3)).astype(np.uint64)<<np.uint64(2*i))
    return v,r,bad
def one(j):
    acc,sp=j; f=f'{STR_WORK}/outcome/isolates/ascan/{acc}.npz'
    if os.path.exists(f): return
    b=subprocess.run([STR_WORK+'/outcome/isolates/as',f'{STR_WORK}/outcome/isolates/loci_{sp}.tsv',f'{STR_WORK}/outcome/isolates/g/{acc}.fna'],capture_output=True).stdout; h=np.frombuffer(b,np.int64,3); np.savez_compressed(f,n=np.frombuffer(b,np.int32,h[0],24).astype(np.int16),k=np.frombuffer(b,np.uint64,h[1],24+4*h[0]),size=h[2])
def dl(b):
    b=[x for x in b if not os.path.exists(f'{STR_WORK}/outcome/isolates/g/{x}.fna')]
    if not b: return
    z=f'{STR_WORK}/outcome/isolates/{b[0]}.zip'; subprocess.run(['curl','-s','-m','500','--retry','3','-o',z,'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+'%2C'.join(b)+'/download?include_annotation_type=GENOME_FASTA'])
    try:
        Z=zipfile.ZipFile(z)
        for n in Z.namelist():
            if n.endswith('.fna'): open((STR_WORK+'/outcome/isolates/g/')+n.split('/')[-2]+'.fna','wb').write(Z.read(n))
    except Exception as e: print(b[0],repr(e)[:80],flush=True)
    if os.path.exists(z): os.remove(z)
def chunk(J): dl([x[0] for x in J]); [one(j) for j in J if os.path.exists(f'{STR_WORK}/outcome/isolates/g/{j[0]}.fna')]
if __name__=='__main__':
    c.to_csv(STR_WORK+'/outcome/isolates/coh_asm.csv',index=False); J=list(zip(c.asm,c.sp)); print(len(J),flush=True)
    with ProcessPoolExecutor(6) as e:
        for i,_ in enumerate(e.map(chunk,[J[i:i+25] for i in range(0,len(J),25)])): print(i,end=' ',flush=True)
    print('DONE')
