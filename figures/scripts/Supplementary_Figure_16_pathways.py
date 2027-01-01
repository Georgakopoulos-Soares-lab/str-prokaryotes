# Supplementary Figure 16: pathways, chromosome position and array number
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_11_pathways'))
fig=plt.figure(figsize=(nf.W,150*nf.MM)); a=fig.add_axes([.07,.445,.36,.43])
for l,(c_,m_) in cl_.items(): q=PA[(PA['repeat']==l)&(PA.exp>=10)&(PA.obs>0)]; a.plot(q.plain,q.adjusted,m_,ms=2.6,mfc='none',mec=c_,mew=.6,label={'G/C tract':'G/C tracts','frame-shifting':'all frame-shifting','6 or 9 bp unit':'6 or 9 bp units','array':'STR loci'}[l])
a.plot([.1,6],[.1,6],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(a,'x',[.1,.3,1,3]); nf.logt(a,'y',[.1,.3,1,3]); a.set_xlim(.08,6); a.set_ylim(.08,6); a.legend(loc='upper left'); a.set_xlabel('Repeats in a pathway, observed / expected'); a.set_ylabel('Same, at equal chromosome position and strand')
P=load('gene_screen_details')['pathways']; P=P[P.source=='Broad pathway'].set_index(['measure','name']); rows=list(P.loc['y_arrays'].zc.sort_values(ascending=False).index); b=fig.add_axes([.69,.075,.255,.80]); sm=nf.zdots(b,lambda r,m:(P.loc[(m,r)].zc,P.loc[(m,r)].q) if (m,r) in P.index else None,rows); b.set_yticks(range(len(rows)),rows,fontsize=5.6); nf.zkey(fig,[.74,.045,.18,.012],sm)
fig.text(.006,.965,'a',fontsize=8,fontweight='bold',va='center'); fig.text(.46,.965,'b',fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_16_pathways')
