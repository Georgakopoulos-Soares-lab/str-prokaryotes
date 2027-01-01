"""across species: are the copies transcribed, joined to both neighbours, and do coverage or read ends break at the junctions more than in matched ordinary genes?"""
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,numpy as np,pandas as pd
rng=np.random.default_rng(1)
I=pd.read_csv(R.C+'/runinfo.csv'); f=pd.read_pickle(R.C+'/fam.pkl');c=pd.read_pickle(R.C+'/ctl.pkl')
cp=pd.read_csv(STR_WORK+'/results/TIGR02436_copies.csv').drop_duplicates('assembly').set_index('assembly')
MINCDS=float(os.environ.get('MINCDS',5e4)); ok=I[I.pe&(I.n_cds>=MINCDS)&(I.overall>=50)&(I.sf>=.9)]
print('runs',len(I),'PE',int(I.pe.sum()),'pass',len(ok),'species',ok.asm.nunique()); K=set(zip(ok.asm,ok.run))
def pick(d): d=d[[x in K for x in zip(d.asm,d.run)]].copy(); d['genus']=d.asm.map(cp.genus); d['phylum']=d.asm.map(cp.phylum); return d
f,c=pick(f),pick(c); f['set']=f.asm+'|'+f.tag; c['set']=c.asm+'|'+c['set'].astype(str)
# all copies, whether or not their neighbours are expressed
rows=[]
for a,r in K:
    o=pd.read_pickle(f'{R.C}/feat/{a}.{r}.pkl')['F']; o=o[o.fam]; rows.append(o.assign(genus=cp.genus.get(a),phylum=cp.phylum.get(a)))
A=pd.concat(rows); A['sense']=A.nX-A.naX
A=A.groupby(['asm','tag']).agg(genus=('genus','first'),phylum=('phylum','first'),same=('same','first'),score=('score','first'),nX=('nX','sum'),naX=('naX','sum'),pct=('pctX','mean')).reset_index()
A.to_csv(R.C+'/all_copies.csv',index=False)
print('copies',len(A),'species',A.asm.nunique(),'genera',A.genus.nunique(),A.phylum.value_counts().to_dict())
print('>=10 sense fragments',(A.nX>=10).sum(),'; sense >=3x antisense among them',((A.nX>=10)&(A.nX>=3*A.naX)).sum(),'; median expression percentile',round(A.pct.median(),2),A.pct.quantile([.25,.75]).round(2).tolist())
agg=dict(genus=('genus','first'),phylum=('phylum','first'),score=('score','first'),brU=('brU','sum'),brD=('brD','sum'),dipU=('dipU','mean'),dipD=('dipD','mean'),p5U=('p5U','mean'),p3U=('p3U','mean'),p5D=('p5D','mean'),p3D=('p3D','mean'),rel=('rel','mean'),du=('du','mean'),flU=('flU','sum'),flD=('flD','sum'))
f1=f.groupby(['set']).agg(**agg).reset_index(); c1=c.assign(k=c['set']+'>'+c.tag).groupby('k').agg(set=('set','first'),**agg).reset_index()
f1['both']=(f1.brU>=2)&(f1.brD>=2);c1['both']=(c1.brU>=2)&(c1.brD>=2)
f1.to_csv(R.C+'/f1.csv',index=False);c1.to_csv(R.C+'/c1.csv',index=False)
def comp(q,m,lab,stat=np.nanmedian):
    x=q.set_index('set')[m].astype(float); y=c1[c1.set.isin(x.index)].groupby('set')[m].agg('mean' if m=='both' else 'median').astype(float); j=pd.concat([x,y],axis=1,keys=['x','y']).dropna(); j['g']=q.set_index('set').genus
    d=j.x-j.y; st=np.mean if m=='both' else np.median; gs={g:v.values for g,v in d.groupby(j.g)}; ks=list(gs)
    b=[st(np.concatenate([gs[ks[i]] for i in rng.integers(0,len(ks),len(ks))])) for _ in range(2000)]
    print(f'{lab:22s} {m:5s} n={len(j):3d} genera={len(ks):2d} family {st(j.x):.2f} control {st(j.y):.2f} difference {st(d):.2f} [{np.percentile(b,2.5):.2f}, {np.percentile(b,97.5):.2f}]')
E30=f1[(f1.flU>=5)&(f1.flD>=5)]
for lab,q in(('all',E30),('hairpin >=30',E30[E30.score>=30]),('hairpin <30',E30[E30.score<30])):
    print(lab,len(q),'both junctions bridged',int(q.both.sum()))
    for m in('both','dipU','dipD','p5U','p3U','p5D','p3D','rel','du'): comp(q,m,lab)
