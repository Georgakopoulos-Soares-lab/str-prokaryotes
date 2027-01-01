# reads of all sputum samples; used by sputum_patients.py
import glob,os,numpy as np,pandas as pd
s=pd.read_pickle('spt/sel.pkl').drop_duplicates('acc').set_index('acc'); F=sorted(glob.glob('spt/full/*.npz')); C=np.array([np.load(f)['counts'] for f in F]).astype(float); acc=[os.path.basename(f)[:-4] for f in F]
M=s.loc[acc,['bioproject','biosample','sample_name','collection_date_sam']].reset_index(); M['depth']=np.median(C.sum(2),1)
pos=pd.read_csv('lab/loci.tsv',sep='\t',header=None)[0].values.astype(int)
from load import L,J
jx={n:int(np.where(np.abs(pos-L.s[J[n]])<3)[0][0]) for n in ('mucA','pirA','mexB')}
