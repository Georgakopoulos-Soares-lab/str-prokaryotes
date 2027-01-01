import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import re,subprocess,os,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
from concurrent.futures import ProcessPoolExecutor
M='https://sra-pub-metadata-us-east-1.s3.amazonaws.com/'
RX=r'(?i)"[^"]*(respon|outcome|remission|recist|pfs|mortal|death|surviv|relaps|recurr|eradicat|cure|treatment_fail|clinical_benefit)[^"]*"\s*:|non-?_? ?respon|\bresponder'
def one(k):
    t=(STR_WORK+'/outcome/isolates/mg_')+os.path.basename(k); subprocess.run(['curl','-sf','--retry','3','-o',t,M+k],check=True); q=pq.ParquetFile(t); r=[]
    for g in range(q.num_row_groups):
        x=q.read_row_group(g,columns=['acc','biosample','bioproject','organism','platform','assay_type','librarysource','librarylayout','mbases','avgspotlen','jattr']); x=x.filter(pc.and_(pc.is_in(x['librarysource'],value_set=pa.array(['METAGENOMIC','METATRANSCRIPTOMIC','GENOMIC','TRANSCRIPTOMIC'])),pc.is_in(x['assay_type'],value_set=pa.array(['WGS','WGA','OTHER','RNA-Seq'])))); x=x.filter(pc.or_(pc.match_substring_regex(x['organism'],'(?i)metagenom|microbio'),pc.is_in(x['librarysource'],value_set=pa.array(['METAGENOMIC','METATRANSCRIPTOMIC'])))); r.append(x.filter(pc.match_substring_regex(x['jattr'],RX)).to_pandas())
    os.remove(t); return pd.concat(r)
if __name__=='__main__':
    K=re.findall(r'<Key>(.*?)</Key>',subprocess.run(['curl','-sf',M+'?list-type=2&prefix=sra/metadata/'],capture_output=True,text=True,check=True).stdout)
    with ProcessPoolExecutor(2) as e: d=pd.concat(e.map(one,K)).drop_duplicates('acc')
    d.to_pickle(STR_WORK+'/outcome/isolates/mg.pkl'); print(len(d),'DONE')
