# origins of broken genes in chronic lung infection and in other isolates
from broken import *
from scipy.stats import binomtest
A=pd.read_pickle('A.pkl'); bad=np.isin(asm,A[A.project.isin(['PRJNA788460','PRJNA990946','PRJNA998576'])].acc.values); ch,ot=chronic&~bad&H,other&H
rep={n:(O[:,J[n]]==4) for n in ('mexB','pirA','mucA')}; NAME={'PA0929':'pirR','PA0930':'pirS'}
mmr=[tags.index(t) for t in ('PA3620','PA4946','PA5443')]; nohyp=np.isin(ST[:,mmr],[1]).all(1)
def table(ch,ot):
    rows=[]
    for i in range(ngen):
        if CALL[ch|ot,i].mean()<.8: continue
        l=LOF[:,i]; r=l&~rep[nm[i]] if nm[i] in rep else l; g1,g2=(CALL[:,i]&ch).sum(),(CALL[:,i]&ot).sum()
        rows.append((tags[i],NAME.get(tags[i],nm[i]),cds['product'][tags[i]],len(G[i][2]),g1,g2,(l&ch).sum(),(l&ot).sum(),orig(l&ch)[0],orig(l&ot)[0],(r&ch).sum(),(r&ot).sum(),orig(r&ch)[0],orig(r&ot)[0]))
    T=pd.DataFrame(rows,columns='locus_tag gene product length_bp readable_chronic readable_other broken_chronic broken_other origins_chronic origins_other broken_chronic_without_repeat broken_other_without_repeat origins_chronic_without_repeat origins_other_without_repeat'.split())
    a,b=T.origins_chronic_without_repeat,T.origins_other_without_repeat; T['tested']=((a+b)>=8)&((T.broken_chronic+T.broken_other)/(T.readable_chronic+T.readable_other)<=.2); p0=a[T.tested].sum()/(a+b)[T.tested].sum(); T['share_chronic']=a/(a+b).clip(lower=1); T['p']=[binomtest(int(x),int(x+y),p0,alternative='greater').pvalue if t else np.nan for x,y,t in zip(a,b,T.tested)]; T=T.sort_values('p'); T['rank']=np.where(T.tested,T.p.rank(method='min'),np.nan); return T,p0
T,p0=table(ch,ot); T.to_csv('res/genes.csv',index=False); R,_=table(ch&nohyp,ot&nohyp); R.to_csv('res/genes_repair_intact.csv',index=False)
k=['mucA','mexA','mexB','oprM','pirA','pirR','mexR','nalC','nalD']; sh=lambda t:t[t.gene.isin(k)|t.locus_tag.isin(['PA3721','PA3574'])][['locus_tag','gene','origins_chronic_without_repeat','origins_other_without_repeat','p','rank']].to_string(index=False)
print('genomes',H.sum(),'chronic',ch.sum(),'other',ot.sum(),'tested',T.tested.sum(),'background',round(p0,3)); print(sh(T)); print(sh(R))
rows=[]; key={**{t:i for i,t in enumerate(nm)},'pirR':tags.index('PA0929'),'nalC':tags.index('PA3721'),'nalD':tags.index('PA3574')}
for n in 'mexA mexB oprM mexR nalC nalD pirA pirR'.split():
    i=key[n]
    for src,s in (('chronic lung infection',ch),('other',ot)):
        m,I,l=orig(LOF[:,i]&s)
        for o in range(m):
            w=I[l==o]; c=pd.Series(list(zip(ST[w,i],PO[w,i]))).value_counts().index[0]; rows.append((n,src,o+1,len(w),{2:'frameshift',3:'stop',4:'interrupted'}[int(c[0])],int(c[1]),len(G[i][2]),bool(n in rep and rep[n][w].mean()>.5)))
pd.DataFrame(rows,columns='gene source origin genomes cause position_bp length_bp at_the_repeat'.split()).to_csv('res/origins.csv',index=False)
