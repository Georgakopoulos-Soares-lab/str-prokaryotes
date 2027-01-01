"""Shuffled control for the reading frames of variable repeats (Fig. 5a), and the same comparison with one strain per lineage (Supplementary Data 11, sheet Frame_control).

python 53_reading_frame_control.py [output file]
Needs only data/reading_frames/frames.csv.gz of this repository: for 431 variable loci in genes of twelve species, the reading frame (tract length modulo 3) and the state of the gene
(1 = the repeat lies in a coding sequence not marked as a pseudogene) in every strain with the locus, and the lineage of the strain.
The share of strains with an intact gene is compared between the frames that at least three strains have.
1. Frames are shuffled among the strains of a locus, 1,000 times here; Fig. 5a used 50 times (7 of 21,550 shuffles reached 0.8). This keeps the number of strains in each frame, so the same frames are compared.
2. Lineages are groups of strains that share at least 99% (or 90%) of their core-gene alleles (average linkage). One strain is drawn at random per lineage, frames need three strains
   again, and frames are shuffled as before. The table gives means over 20 draws. One minute."""
import os,sys,numpy as np,pandas as pd
F=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','reading_frames','frames.csv.gz')); rng=np.random.default_rng(4); rows=[]
D=[(g.frame.values,g.intact.values,{t:g[f'lineage_{t}'].values for t in (99,90)}) for _,g in F.groupby(['species','locus'])]
def diff(f,on):
    n=np.bincount(f,minlength=3); k=n>=3
    if k.sum()<2: return np.nan
    s=np.bincount(f,on,3)[k]/n[k]; return s.max()-s.min()
def run(L,R=50):
    o=np.array([diff(f,on) for f,on in L]); k=np.isfinite(o); s=np.array([[diff(rng.permutation(f),on) for _ in range(R)] for (f,on),i in zip(L,k) if i]); return k.sum(),(o[k]>=.8-1e-9).sum(),(o[k]>=.8-1e-9).mean(),s.size,(s>=.8-1e-9).sum(),(s>=.8-1e-9).mean()
rows.append(('All strains',*run([d[:2] for d in D],1000)))
for t in (99,90):
    X=[]
    for _ in range(20):
        L=[]
        for f,on,l in D: k=rng.permutation(len(f)); k=k[np.unique(l[t][k],return_index=True)[1]]; L.append((f[k],on[k]))
        X.append(run(L))
    rows.append((f'One strain per lineage, {t}% of alleles shared',*np.mean(X,0)))
T=pd.DataFrame(rows,columns='strains loci loci_at_0.8_or_more share shuffles shuffles_at_0.8_or_more share_of_shuffles'.split()); print(T.round(5).to_string(index=False))
if len(sys.argv)>1: T.to_csv(sys.argv[1],index=False)
