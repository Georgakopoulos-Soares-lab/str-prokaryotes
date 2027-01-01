# lengths of all repeats, sources and closest relatives of the P. aeruginosa genomes; used by the other scripts
import os,numpy as np,pandas as pd
P=os.environ['PACKAGE'].rstrip('/')+'/'; z=np.load(P+'7_Intermediate_files/clinical/repeat_lengths_P_aeruginosa.npz'); L=pd.read_csv(P+'7_Intermediate_files/clinical/repeats_PAO1.csv.gz')
O=z['lengths']; NB=z['neighbors'].astype(int); asm=z['assembly']
g=pd.read_csv(P+'6_Tables_CSV/Supplementary_Data_16_clinical_contractions/P_aeruginosa_genomes.csv').set_index('assembly').loc[asm].reset_index()
chronic=g.source.isin(['cystic fibrosis','bronchiectasis or COPD']).values; other=g.source.isin(['other infections','environment']).values
J={n:int(np.where(L.s+1==p)[0][0]) if (L.s+1==p).any() else int(np.where((L.s-p).abs()<3)[0][0]) for n,p in (('mexB',473785),('pirA',1019499),('mucA',832338))}
from scipy import sparse
from scipy.sparse.csgraph import connected_components
def orig(ch,k=5):
    "putative independent origins: changed genomes are linked if one is among the k nearest of the other"
    I=np.where(ch)[0]
    if not len(I): return 0,I,np.array([],int)
    nb=NB[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I)); m,l=connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False); return m,I,l
