# finds sputum sequencing runs in the public metadata of the Sequence Read Archive
import re,subprocess,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
M='https://sra-pub-metadata-us-east-1.s3.amazonaws.com/'; K=re.findall(r'<Key>(.*?)</Key>',subprocess.run(['curl','-sf',M+'?list-type=2&prefix=sra/metadata/'],capture_output=True,text=True,check=True).stdout); print(len(K),flush=True); C=['acc','biosample','bioproject','organism','platform','assay_type','librarysource','libraryselection','mbases','sample_name','collection_date_sam','center_name','jattr']
def f(i):
    t='part.parquet'; out=[]; subprocess.run(['curl','-sf','--retry','3','-o',t,M+K[i]],check=True); q=pq.ParquetFile(t)
    for g in range(q.num_row_groups):
        x=q.read_row_group(g,columns=C); o=pc.utf8_lower(x['organism']); k=pc.and_(pc.match_substring_regex(o,'metagenome|human|homo sapiens'),pc.match_substring_regex(pc.utf8_lower(x['jattr']),'cystic fibrosis|bronchiectasis|sputum')); k=pc.and_(k,pc.is_in(x['assay_type'],value_set=pa.array(['WGS','WGA','OTHER','RNA-Seq','Metagenomic']))); out.append(x.filter(k).to_pandas())
    return pd.concat(out)
R=[]
for i in range(len(K)):
    R.append(f(i)); (i%5==0) and print(i,sum(map(len,R)),flush=True)
pd.concat(R).to_pickle('spt.pkl'); print('done',flush=True)
