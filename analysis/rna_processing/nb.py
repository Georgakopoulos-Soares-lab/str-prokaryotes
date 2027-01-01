"""neighbour expression: the same two genes with and without a TIGR02436 insertion between them, across species of a phylum.
du = log2(downstream TPM / upstream TPM). For each pair in each genome: du minus the mean du of the uninterrupted pair in other genera of the phylum.
Compared with uninterrupted pairs and with pairs parted by another short gene in the same genomes."""
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,numpy as np,pandas as pd,re
from scipy.stats import wilcoxon
rng=np.random.default_rng(3)
I=pd.read_csv(R.C+'/runinfo.csv');I=I[I.pe&(I.n_cds>=3e4)&(I.overall>=50)]; cp=pd.read_csv(STR_WORK+'/results/TIGR02436_copies.csv').drop_duplicates('assembly').set_index('assembly')
norm=lambda p:re.sub(r'(family )?protein$','',str(p)).strip().lower(); bad=re.compile('hypothetical|^$|domain-containing|uncharacterized|^duf|transposase|integrase'); P=[]
for a,q in I.groupby('asm'):
    g=R.genes(a);s=R.fasta(a); G=[pd.read_pickle(f'{R.C}/feat/{a}.{r}.pkl')['genes'] for r in q.run]; G=[x[~x.tag.duplicated()].set_index('tag') for x in G]
    g['tpm']=g.tag.map(pd.concat([x.tpm for x in G],axis=1).mean(axis=1)); g['n']=g.tag.map(pd.concat([x.n for x in G],axis=1).sum(axis=1)); g['fam']=g['product'].map(lambda x:bool(R.FAM.search(x)))
    g=g[g.kind=='CDS'].reset_index(drop=True); g['np']=g['product'].map(norm); g['bad']=g.np.map(lambda x:bool(bad.search(x))); L=g.to_dict('records')
    for i in range(len(L)-1):
        x=L[i]
        if x['bad'] or x['fam']: continue
        for j in(i+1,i+2):
            if j>=len(L): continue
            y=L[j]; m=L[i+1] if j==i+2 else None
            if y['bad'] or y['fam'] or x['seq']!=y['seq'] or x['strand']!=y['strand'] or x['np']==y['np']: continue
            if m is None:
                if y['start']-x['end']>250: continue
                kind='direct'
            else:
                if m['strand']!=x['strand'] or not 0<=m['start']-x['end']<=350 or not 0<=y['start']-m['end']<=350 or not 200<=m['end']-m['start']<=520: continue
                kind='TIGR02436' if m['fam'] else 'other gene'
            U,D=(x,y) if x['strand']=='+' else (y,x); sc=np.nan
            if kind=='TIGR02436': S=s[x['seq']]; sc=R.ir(S[max(0,m['start']-150):m['start']],S[m['end']:m['end']+150])[0]
            P.append(dict(asm=a,phylum=cp.phylum.get(a),genus=cp.genus.get(a),kind=kind,score=sc,U=U['np'],D=D['np'],tagU=U['tag'],tagD=D['tag'],mid=m['tag'] if m else '',nU=U['n'],nD=D['n'],tpmU=U['tpm'],tpmD=D['tpm'],du=np.log2((D['tpm']+1)/(U['tpm']+1))))
P=pd.DataFrame(P); P=P[P.nU+P.nD>=50]
d=P[P.kind=='direct'].groupby(['phylum','U','D','genus']).du.mean().reset_index(); t=d.groupby(['phylum','U','D']).du.agg(['sum','size']).reset_index()
P=P.merge(t,on=['phylum','U','D'],how='inner').merge(d.rename(columns={'du':'own'}),on=['phylum','U','D','genus'],how='left')
has=P.own.notna(); P['nref']=P['size']-has; P['ref']=(P['sum']-P.own.fillna(0))/P.nref.where(P.nref>0); P.drop(columns=['sum','size','own']).to_csv(R.C+'/pairs_all.csv',index=False); P=P[P.nref>=1]; P['diff']=P.du-P.ref; P.drop(columns=['sum','size','own']).to_csv(R.C+'/pairs.csv',index=False)
def boot(x,g,st=np.median,n=4000):
    z={k:v.values for k,v in x.groupby(g)};k=list(z); b=[st(np.concatenate([z[k[i]] for i in rng.integers(0,len(k),len(k))])) for _ in range(n)]; return np.percentile(b,[2.5,97.5]).round(2),len(k)
gI=set(P[P.kind=='TIGR02436'].asm)
for lab,q in(('TIGR02436',P[P.kind=='TIGR02436']),(' hairpin>=30',P[P.score>=30]),(' hairpin<30',P[P.score<30]),('direct, same genomes',P[(P.kind=='direct')&P.asm.isin(gI)]),('other short gene, same genomes',P[(P.kind=='other gene')&P.asm.isin(gI)]),('other short gene, all',P[P.kind=='other gene'])):
    ci,k=boot(q['diff'],q.genus); print(f"{lab:32s} n={len(q):5d} genera={k} median {q['diff'].median():.2f} {ci} lower in {(q['diff']<0).mean():.2f}; wilcoxon {wilcoxon(q['diff']).pvalue:.2g}")
# centre on the genome's own uninterrupted pairs
c=P[P.kind=='direct'].groupby('asm')['diff'].median(); q=P[P.kind=='TIGR02436'].copy(); q['cd']=q['diff']-q.asm.map(c); ci,k=boot(q.cd,q.genus); gm=q.groupby('genus').cd.mean(); print('genome-centred',len(q),k,round(q.cd.median(),2),ci,'wilcoxon',wilcoxon(q.cd).pvalue,'; genus means n',len(gm),round(gm.median(),2),'lower',(gm<0).sum(),wilcoxon(gm).pvalue)
o=P[P.kind=='other gene'].copy();o['cd']=o['diff']-o.asm.map(c); print('other gene centred',len(o),round(o.cd.median(),2),boot(o.cd,o.genus))
for w in 2,3,5: v=q[q.nref>=w]; print('refs>=',w,len(v),round(v.cd.median(),2),boot(v.cd,v.genus)[0])
