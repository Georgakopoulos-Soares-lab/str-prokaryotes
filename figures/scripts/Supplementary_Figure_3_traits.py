# Supplementary Figure 3: traits against the number of arrays, and the temperature effect in subsets
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Figure_2_size_temperature'))
LSH={'Finished':('Complete genomes',nf.FIN,'o'),'Isolate draft':('Draft genomes',nf.ISO,'s'),'MAG':('Metagenome-assembled',nf.MAG,'^'),'All':('All species',nf.INK,'D')}
def resid(d,y='y_arr'):
    r=S.fit(d,y); g=S.z(d.gcf.values); e=d[y]-np.column_stack([S.z(np.log2(d.bp.values)),g,g**2])@r['b']; return e-e.median()
def tbins(d,edges=(0,15,22,27,32,37.5,42,50,60,75,110)):
    q=d[d.tempg.notna()].copy(); q['e']=resid(q); rg=np.random.default_rng(0); rows=[]
    for k_,x in q.groupby(pd.cut(q.tempg,edges),observed=True):
        if len(x)<15: continue
        o_=x.groupby('order').e.agg(['sum','size']); bs=[(lambda w:w['sum'].sum()/w['size'].sum())(o_.iloc[rg.integers(0,len(o_),len(o_))]) for _ in range(1000)]; rows.append((x.tempg.mean(),x.e.mean(),*np.percentile(bs,[2.5,97.5]),len(x)))
    return pd.DataFrame(rows,columns='t e lo hi n'.split())
def temp_subsets(AL):
    rows=[]
    for lay in ('Finished','Isolate draft'):
        d=AL[AL.layer==lay]
        for lab,s_ in (('All species',d.tempg.notna()),('Growth below 45 °C',d.tempg<45),('Measured optimum only',d.temp_opt.notna()),('Bacteria',d.domain=='Bacteria'),('Archaea',d.domain=='Archaea'),('Pseudomonadota',d.phylum=='Pseudomonadota'),('Bacillota, all groups',d.phylum.fillna('').str.startswith('Bacillota')),('Actinomycetota',d.phylum=='Actinomycetota'),('Bacteroidota',d.phylum=='Bacteroidota')):
            r=S.fit(d[s_],'y_arr',('tempg',)); k=10/r['sd'][0]; rows.append((lay,lab,r['n'],2**(r['b'][0]*k),2**((r['b'][0]-1.96*r['SE'][0])*k),2**((r['b'][0]+1.96*r['SE'][0])*k),r['P'][0]))
    return pd.DataFrame(rows,columns='layer subset n fold lo hi p'.split())
def fig2(AL,EV2,TS,name='Figure_2_size_temperature'):
    fig=plt.figure(figsize=(nf.W,86*nf.MM)); g2=fig.add_gridspec(1,2,left=.215,right=.985,top=.90,bottom=.125,wspace=.72,width_ratios=[1.25,1]); c,d=[fig.add_subplot(g2[i]) for i in (0,1)]
    order=['Genome size']+list(TRT.values()); sdA=EV2[(EV2.layer=='All')].drop_duplicates('trait').set_index('trait').sd; y0=len(order)-1-np.arange(len(order)); off={'Finished':.27,'Isolate draft':.09,'MAG':-.09,'All':-.27}
    for l in off:
        e=EV2[(EV2.outcome=='y_arr')&(EV2.layer==l)].set_index('trait').reindex(order); k=(sdA.reindex(order)/e.sd).values; sig=((e.q<.05)|((e.index=='Genome size')&(e.p<.05))).values; ok=e.beta.notna().values
        nf.forest(c,2**(e.beta*k).values[ok],2**((e.beta-1.96*e.se)*k).values[ok],2**((e.beta+1.96*e.se)*k).values[ok],(y0+off[l])[ok],LSH[l][1],LSH[l][2],sig[ok],ms=2.8,lw=.7)
    from matplotlib.lines import Line2D
    c.legend([Line2D([],[],marker=LSH[l][2],color=LSH[l][1],lw=.7,ms=3) for l in off],[LSH[l][0] for l in off],loc='lower left',bbox_to_anchor=(-.62,1.0),ncols=4,columnspacing=1)
    c.set_yticks(y0,order); c.tick_params(axis='y',length=0); c.set_ylim(-.6,len(order)-.4); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(c,'x',[.5,.7,1,1.4,2,2.8]); c.set_xlabel('Fold change in STR arrays, per SD or for presence')
    for i in range(1,len(order),2): c.axhspan(i-.5,i+.5,color='#F4F4F4',lw=0,zorder=-1)
    sb=list(dict.fromkeys(TS.subset)); y1=len(sb)-1-np.arange(len(sb))
    for l,dy in (('Finished',.14),('Isolate draft',-.14)): t=TS[TS.layer==l].set_index('subset').loc[sb]; nf.forest(d,t.fold,t.lo,t.hi,y1+dy,LSH[l][1],LSH[l][2],(t.p<.05).values,ms=3)
    nn=TS.groupby('subset').n.apply(list); d.set_yticks(y1,[f'{s_}\n({nn[s_][0]:,}; {nn[s_][1]:,})' for s_ in sb]); d.tick_params(axis='y',length=0); d.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(d,'x',[.5,.6,.7,.8,.9,1,1.2]); d.set_ylim(-.6,len(sb)-.4); d.set_xlabel('Fold change in STR arrays per 10 °C')
    for i in range(1,len(sb),2): d.axhspan(i-.5,i+.5,color='#F4F4F4',lw=0,zorder=-1)
    nf.letter(c,'a',dx=-98,dy=9); nf.letter(d,'b',dx=-80,dy=9)
    return fig

fig=fig2(AL,EV2,TS)
finish(fig,'Supplementary_Figure_3_traits')
