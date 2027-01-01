# strain names and dates: python isolate_metadata.py PDG000000036.1875.metadata.tsv
from load import *
import sys
c=['Run','asm_acc','biosample_acc','bioproject_center','collection_date','geo_loc_name','host_disease','isolation_source','sample_name','strain','AST_phenotypes']
m=pd.read_csv(sys.argv[1],sep='\t',usecols=c,dtype=str,na_values=['NULL','missing']).drop_duplicates('biosample_acc').rename(columns={'biosample_acc':'biosample'})
g.merge(m,on='biosample',how='left').to_pickle('g.pkl')
