# every WGS run whose sample record has an outcome-like attribute
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import re,subprocess,os,sys,json,pandas as pd,pyarrow.parquet as pq,pyarrow.compute as pc
from concurrent.futures import ProcessPoolExecutor
M='https://sra-pub-metadata-us-east-1.s3.amazonaws.com/'; W=STR_WORK+'/outcome/isolates'
RX=r'(?i)"[^"]*(outcome|mortal|death|died|deceased|surviv|relaps|recurr|reinfect|severity|severe|cured?_|_cure|treatment_fail|treatment_resp|clinical_respon|disease_stage|disease_stat|eradicat|persist|vital_stat|alive|hospital_stay|intensive|icu)[^"]*"\s*:'
def one(k):
    o=f'{W}/p_{os.path.basename(k)[:40]}.pkl'
    if os.path.exists(o): return 0
    t=f'{W}/{os.path.basename(k)}.pq'; subprocess.run(['curl','-sf','--retry','3','-o',t,M+k],check=True); q=pq.ParquetFile(t); r=[]
    for g in range(q.num_row_groups):
        x=q.read_row_group(g,columns=['acc','biosample','bioproject','organism','platform','assay_type','librarysource','mbases','jattr']); x=x.filter(pc.and_(pc.equal(x['librarysource'],'GENOMIC'),pc.is_in(x['assay_type'],value_set=__import__('pyarrow').array(['WGS','WGA','OTHER'])))); x=x.filter(pc.match_substring_regex(x['jattr'],RX)); r.append(x.to_pandas())
    os.remove(t); pd.concat(r).to_pickle(o); return 1
if __name__=='__main__':
    K=re.findall(r'<Key>(.*?)</Key>',subprocess.run(['curl','-sf',M+'?list-type=2&prefix=sra/metadata/'],capture_output=True,text=True,check=True).stdout); print(len(K),flush=True)
    with ProcessPoolExecutor(4) as e:
        for i,_ in enumerate(e.map(one,K)): print(i,flush=True) if i%5==0 else None
    print('DONE')
