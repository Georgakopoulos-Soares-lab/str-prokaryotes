"""Losses at every five-base G/C repeat in P. aeruginosa genes, chronic lung infection against other isolates (Fig. 7e,f, Supplementary Fig. 28c),
growth temperature against number and length (Fig. 1e), and the share of accessory families against array number (Supplementary Data 10).

A complete program: python 33_recurrent_repeats_and_open_genomes.py [data folder]. The data folder is the unpacked Zenodo deposit; the first part also needs 7_Intermediate_files/clinical (docs/WORKING_FILES.md).
The second and third parts also need the compiled src/pic2.so and the GTDB trees (bac.tree, ar.tree) in STR_WORK/.cache/ncbi; they are skipped without them.
"""
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,sys,gzip,pickle,collections,numpy as np,pandas as pd
from scipy import stats,sparse
from scipy.sparse.csgraph import connected_components
A=sys.argv[1] if len(sys.argv)>1 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); I7=A+'/7_Intermediate_files'
z=np.load(I7+'/clinical/repeat_lengths_P_aeruginosa.npz',allow_pickle=True); O,NB=z['lengths'],z['neighbors']; OK=O<250
L=pd.read_pickle(I7+'/clin/pa_L.pkl'); G=pd.read_pickle(I7+'/clin/pa_G.pkl')
g=pd.read_excel(A+'/3_Supplementary_Data/Supplementary_Data_16_clinical_contractions.xlsx',sheet_name='P aeruginosa genomes').set_index('assembly').loc[list(z['assembly'])]; src=g.source.values; bur=g.other_GC_tracts_changed.values
chronic=np.isin(src,['cystic fibrosis','bronchiectasis or COPD']); other=np.isin(src,['other infections','environment'])
usual=np.array([collections.Counter(O[OK[:,j],j].tolist()).most_common(1)[0][0] if OK[:,j].any() else 0 for j in range(O.shape[1])])
def origins(ch,k=5):   # changed genomes are one origin if one is among the five closest genomes of the other
    I=np.where(ch)[0]
    if not len(I): return 0
    nb=NB[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I)); return connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False)[0]
def gene_at(p):
    j=np.searchsorted(G.s.values,p,'right')-1
    for q in (j,j-1):
        if q>=0 and G.e.values[q]>=p: return q
    return -1
rows=[]
for j in np.where((OK.mean(0)>.7)&(L.k.values==1)&L.u.isin(['G','C']).values&(usual==5))[0]:
    ok=OK[:,j]; i=gene_at(L.s[j]+1)
    if i<0 or (O[ok,j]==5).mean()<.8: continue
    loss=ok&(O[:,j]==4); rows.append((L.s[j],G.gene[i],G.tag[i],origins(loss&chronic),origins(loss&other),int((loss&chronic).sum()),int((loss&other).sum()),g.project.values[loss&chronic],j))
T=pd.DataFrame(rows,columns='position gene locus_tag loss_chronic loss_other genomes_chronic genomes_other projects j'.split()); T['projects']=[len(set(p)) for p in T.projects]
top=T.sort_values('loss_chronic',ascending=False).head(3); print(len(T),'five-base G/C repeats in genes; median losses in chronic infection',T.loss_chronic.median()); print(top.drop(columns='j').to_string(index=False))
c=T[(T.loss_chronic+T.loss_other>=10)&~T.position.isin(top.position)]; p0=c.loss_chronic.sum()/(c.loss_chronic+c.loss_other).sum(); print(len(c),'other repeats with ten or more losses, share in chronic infection',round(p0,2))
for r in top.itertuples():
    n=r.loss_chronic+r.loss_other; ok=OK[:,r.j]; loss=ok&(O[:,r.j]==4); low=bur<=2; a,b=[(int((loss&low&m).sum()),int((ok&low&m).sum())) for m in (chronic,other)]
    print(r.gene,'binomial p %.1g'%stats.binomtest(int(r.loss_chronic),int(n),p0,alternative='greater').pvalue,'| at most two other changes',a,b,'Fisher p %.1g'%stats.fisher_exact([[a[0],a[1]-a[0]],[b[0],b[1]-b[0]]])[1])
    print('   by source',{s:(int((loss&(src==s)).sum()),int((ok&(src==s)).sum())) for s in ('cystic fibrosis','bronchiectasis or COPD','other infections','environment')})

N=os.path.join(STR_WORK,'.cache','ncbi')
if not (os.path.exists(N+'/src/pic2.so') and os.path.exists(N+'/bac.tree')): print('trees or src/pic2.so not found: the regressions are skipped'); sys.exit()
sys.path.insert(0,N+'/src'); import strlib as SL
rd=lambda f: pickle.load(open(N+'/'+f,'rb')); I=rd('integ.pkl'); AL=I['AL']; SL.ordlab=AL.set_index('tip')[['order','class','phylum']]; SL.ordlab=SL.ordlab[~SL.ordlab.index.duplicated()]; Q=rd('final2.pkl')['Q']; FT=pd.read_pickle(N+'/FT.pkl')
def model(y,X,tips,grid):
    r=SL.gls(SL.Tree(tips),y,np.column_stack(X),tips,grid=grid); return r['b'][0],max(r['se'][0],r['cr'][0]),max(r['p0'][0],r['p'][0])
# share of accessory families in the named coding sequence of a genome against its number of arrays
d=pd.read_pickle(N+'/scr/genus_acc_raw.pkl'); q=Q.iloc[d.gi.values]; d['tip'],d['bp'],d['gcf'],d['arr']=q.tip.values,q.bp.values,q.gcf.values,FT.arr.reindex(q.index).values; d=d[d.tip.isin(SL.tipi)&d.tip.isin(SL.ordlab.index)&(d.bp_Conserved>1e5)].drop_duplicates('tip'); acc=d.bp_Rare+d.bp_Intermediate; gc=SL.z(d.gcf.values)
b,s,p=model(np.log2(d.arr.values+.5),[SL.z((acc/(acc+d.bp_Conserved)).values),np.log2(d.bp.values),np.log2(d.groupby('genus').gi.transform('size').values),gc,gc**2],list(d.tip),[0,.3,.5,.7,.8,.9,.95,.98]); print(len(d),'genomes, arrays per s.d. of the accessory share %.2f (%.2f-%.2f), p = %.2g'%(2**b,2**(b-1.96*s),2**(b+1.96*s),p))
# growth temperature against number of arrays and units per array, in standard deviations
_,dF,dN=rd('unitscreen.pkl'); al=AL.drop_duplicates('tip').set_index('tip')
def temp(y,bp,gcf,tips,t):
    m=np.isfinite(t)&np.isfinite(y); tp=list(np.asarray(tips)[m]); gc=SL.z(gcf[m]); return (*model((y[m]-y[m].mean())/y[m].std(),[SL.z(t[m]),SL.z(np.log2(bp[m])),gc,gc**2],tp,[0,.3,.5,.7,.8,.9,.95,.98]),int(m.sum()))
f=lambda v:v.values.astype(float)
for lay,u in (('Finished',dF),('Isolate draft',dN)):
    a=AL[(AL.layer==lay)&AL.tip.isin(SL.tipi)&AL.tip.isin(SL.ordlab.index)].drop_duplicates('tip'); print(lay,'number: b %.3f se %.3f p %.2g n %d'%temp(f(a.y_arr),f(a.bp),f(a.gcf),a.tip.values,f(a.tempg)),'| units per array: b %.3f se %.3f p %.2g n %d'%temp(np.log2((f(u.arr6)+.5)/(f(u.arr)-f(u.arr6)+.5)),f(u.bp),f(u.gcf),u.tip.values,f(al.tempg.reindex(u.tip))))
