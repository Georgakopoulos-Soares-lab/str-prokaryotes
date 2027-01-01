import pandas as pd,subprocess,os,zipfile,io,concurrent.futures as c
A=pd.read_csv('/work/outcome/h_pylori/coh.csv').acc.tolist(); os.makedirs('/work/outcome/h_pylori/g',exist_ok=True)
def go(b):
    b=[a for a in b if not os.path.exists(f'/work/outcome/h_pylori/g/{a}.fna')]
    if not b: return 0
    z=f'/work/outcome/h_pylori/{b[0]}.zip'; subprocess.run(['curl','-s','-m','500','--retry','3','-o',z,'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+'%2C'.join(b)+'/download?include_annotation_type=GENOME_FASTA'])
    try:
        for n in (Z:=zipfile.ZipFile(z)).namelist():
            if n.endswith('.fna'): open('/work/outcome/h_pylori/g/'+n.split('/')[-2]+'.fna','wb').write(Z.read(n))
    except Exception as e: print(b[0],repr(e)[:80])
    if os.path.exists(z): os.remove(z)
with c.ThreadPoolExecutor(3) as e: list(e.map(go,[A[i:i+50] for i in range(0,len(A),50)]))
print(len(os.listdir('/work/outcome/h_pylori/g')),'of',len(A))
