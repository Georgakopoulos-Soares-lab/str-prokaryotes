# all 2,181 repeats by the number of patients with two lengths
from load import *
A,B=pd.read_pickle('A.pkl'),pd.read_pickle('B.pkl'); r=np.load(P+'7_Intermediate_files/reads/pseudomonas_reads.npz',allow_pickle=True); T=pd.read_csv(P+'6_Tables_CSV/Supplementary_Data_20_results_from_reads/P_aeruginosa_repeats.csv').set_index('position'); L0=r['position']
jj=[int(np.where((L.s==p)&(L.k==1))[0][0]) if ((L.s==p)&(L.k==1)).any() else int(np.where((L.s==p-1)&(L.k==1))[0][0]) for p in L0]
WA=O[np.ix_(A.ix,jj)]; c=r['counts'][B.ix].astype(float); t=c.sum(2); m=c.argmax(2); base=int(np.argmax([np.median(c[:,:,k].sum(1)) for k in range(8)])); WB=np.where((t>=5)&(c.max(2)>=.8*t),m-base+5,0)
W=np.vstack([WA,WB]); C=pd.concat([A,B]).reset_index(drop=True); g=C.groupby('pat').indices; n=np.zeros((3,len(L0)),int)
for p,I in g.items():
    if len(I)<2: continue
    w=W[I]; lo=(w==4).any(0); ok=(w==5).any(0); hi=(w==6).any(0); n[0]+=lo&ok; n[1]+=lo; n[2]+=hi&ok
F=pd.DataFrame(dict(position=L0,gene=T.gene.reindex(L0).values,product=T['product'].reindex(L0).values,both=n[0],any_loss=n[1],gain=n[2])).sort_values('both',ascending=False); print(F.head(15)[['gene','both']].T.to_string()); F.to_pickle('F.pkl')
