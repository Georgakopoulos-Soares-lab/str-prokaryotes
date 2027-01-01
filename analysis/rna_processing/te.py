import pandas as pd,numpy as np,sys
from scipy.stats import mannwhitneyu
sub=len(sys.argv)>1
C='../.cache/feat/GCF_000016645.1.'
def L(r):
    o=pd.read_pickle(C+r+'.pkl'); G=o['genes']
    if sub: G['n']=(G.n-G.na).clip(lower=0)
    import rnalib as R; q=Q; ln=(q.end-q.start).values; cd=(q.kind=='CDS').values; d=G.n.values/ln; G['tpm']=d/d[cd].sum()*1e6; return o
sys.path.insert(0,'.'); import rnalib as R; Q=R.genes('GCF_000016645.1')
ribo=[L(r) for r in('SRR10100142','SRR10100141','SRR10100140')];rna=[L(r) for r in('SRR10100145','SRR10100144','SRR10100143')]
print('strand',[x['sf'] for x in ribo+rna],[x['n_cds'] for x in ribo+rna])
g=rna[0]['genes'][['tag']].copy(); g['ribo_n']=sum(x['genes'].n for x in ribo);g['rna_n']=sum(x['genes'].n for x in rna)
g['ribo']=np.mean([x['genes'].tpm for x in ribo],0);g['rna']=np.mean([x['genes'].tpm for x in rna],0)
for i in range(3): g[f'te{i}']=np.log2((ribo[i]['genes'].tpm+.5)/(rna[i]['genes'].tpm+.5))
sys.path.insert(0,'.'); import rnalib as R; q=R.genes('GCF_000016645.1'); g=g.merge(q[['tag','start','end','kind','product']],on='tag'); g['len']=g.end-g.start
g=g[(g.kind=='CDS')&(g.rna_n>=60)]; g['te']=g[['te0','te1','te2']].mean(axis=1); g['fam']=g['product'].str.contains('four helix bundle protein'); g['pte']=g.te.rank(pct=True)
print(g[g.fam][['tag','ribo_n','rna_n','ribo','rna','te0','te1','te2','pte']].round(2).to_string())
s=g[(~g.fam)&g.len.between(240,480)]; F=rna[0]['F'];T=F[F.fam]
nb=g[g.tag.isin(list(T.up)+list(T.dn))&~g.fam]
print('median log2TE fam,neigh,short,all',g[g.fam].te.median(),nb.te.median(),s.te.median(),g[~g.fam].te.median(),len(nb),len(s),len(g))
print(mannwhitneyu(g[g.fam].te,s.te),mannwhitneyu(g[g.fam].te,nb.te)); print('hypo short',s[s['product'].str.contains('hypothetical')].te.describe())
a=T.set_index('tag'); 
print('RNA X vs mean of neighbours log2'); r=g.set_index('tag').rna
print([(t,round(np.log2(r.get(t,np.nan)/np.sqrt(r.get(x.up,np.nan)*r.get(x.dn,np.nan))),2)) for t,x in a.iterrows()])
