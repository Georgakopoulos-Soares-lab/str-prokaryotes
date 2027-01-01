# Supplementary Figure 25: variable repeats of twelve species and raw reads
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_19_raw_reads'))
TC=['#C08A1E','#1F8A7D','#EE9CA1','#A9A6B4','#8F86C9','#3B2F63']; TL=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit']
d8=load('Figure_8_switching'); VT,SH=d8['VT'],d8['SH']
HH=136; fig=plt.figure(figsize=(nf.W,HH*nf.MM))
# a: repeat types among variable loci
a=fig.add_axes([.17,.585,.68,.35]); y=np.arange(12)[::-1]; left=np.zeros(12); tot=VT['var'].values
for i in range(6): v=VT[f't{i}'].values/tot*100; a.barh(y,v,left=left,color=TC[i],height=.72,label=TL[i],lw=.4,edgecolor='white'); left+=v
for yy_,r in zip(y,VT.itertuples()): a.text(101,yy_,f'{getattr(r,"var"):,}'.replace(',',',')+f' ({100*r.var_gene/getattr(r,"var"):.0f}%)',va='center',fontsize=6)
a.text(101,12.0,'Loci (in genes)',fontsize=6,va='center'); a.set_yticks(y,[it(SH[c])+f' ({n})' for c,n in zip(VT.case,VT.strains)]); a.set_xlim(0,100); a.set_ylim(-.6,11.6); a.set_xlabel('Variable repeat loci (%)'); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False); h,l=a.get_legend_handles_labels(); fig.legend(h,l,loc='upper left',bbox_to_anchor=(.09,.535),ncols=6,handlelength=1,columnspacing=.9)
# b-d: raw reads
a=fig.add_axes([.07,.085,.235,.32]); vv=V_[V_.ln<=80]; ct=vv.groupby(['ln','mode']).size().reset_index(name='n'); a.plot([5,85],[5,85],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.scatter(ct.ln,ct['mode'],s=2+3*np.log2(ct.n),facecolors='none',edgecolors=nf.FIN,linewidths=.6); a.set_xlabel('Tract length in assembly (bp)'); a.set_ylabel('Commonest length in reads (bp)'); a.set_xlim(5,85); a.set_ylim(5,85)
b=fig.add_axes([.40,.085,.24,.32]); V_['one']=V_.k==1; bins=[0,9,11,14,19,29,200]; bl=['≤9','10–11','12–14','15–19','20–29','≥30']; V_['lb']=pd.cut(V_.ln,bins,labels=bl)
from scipy.stats import binomtest
for o_,c_,m_,d,t_ in ((True,nf.GCc,'o',-.1,'single-base tracts'),(False,nf.ISO,'s',.1,'longer units')):
    g=V_[V_.one==o_].groupby('lb',observed=True).agree.agg(['sum','size']); xi=np.array([bl.index(z) for z in g.index])+d; ci=[binomtest(int(s1),int(n1)).proportion_ci(method='wilson') for s1,n1 in g.values]; b.vlines(xi,[z.low*100 for z in ci],[z.high*100 for z in ci],color=c_,lw=.8); b.plot(xi,100*g['sum']/g['size'],m_,color=c_,ms=3.2,label=t_)
b.set_xticks(range(6),bl); b.set_ylim(60,101); b.set_xlabel('Tract length in assembly (bp)'); b.set_ylabel('Reads agree with assembly (%)'); b.legend(loc='lower left')
c=fig.add_axes([.785,.085,.185,.32]); nf.forest(c,MHr.long_only_over_short,MHr.lo,MHr.hi,[2,1,0],nf.MAG,fill=((MHr.lo>1)|(MHr.hi<1)).values); c.set_yticks([2,1,0],['A/T tracts','G/C tracts','Longer units']); c.tick_params(axis='y',length=0); nf.logt(c,'x',[1,1.5,2,3]); c.set_xlim(.8,3); c.set_ylim(-.6,2.6); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.set_xlabel('Lengths found in one genome only,\nlong reads only / with short reads')
for l_,x_,y_ in (('a',.006,.965),('b',.006,.44),('c',.335,.44),('d',.685,.44)): fig.text(x_,y_,l_,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_25_raw_reads')
