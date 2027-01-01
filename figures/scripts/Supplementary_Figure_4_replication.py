# Supplementary Figure 4: agreement between complete and draft genomes
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_2_replication')); K=load('gene_screen_details')['families']; HH=78
fig=plt.figure(figsize=(nf.W,HH*nf.MM)); a=fig.add_axes([.075,.16,.35,.72]); b=fig.add_axes([.665,.16,.32,.72])
for k,l,c,m in (('y_arrays','STR loci',nf.FIN,'o'),('y_gc','G/C tracts',nf.GCc,'s'),('y_at','A/T tracts',nf.ATc,'^'),('y_24','2–4 bp units',nf.MAG,'D')):
    t=K[k]; x,y_=t.effect_complete,t.effect_draft; a.errorbar(x,y_,xerr=1.96*t.se_complete,yerr=1.96*t.se_draft,fmt='none',ecolor=c,elinewidth=.4,alpha=.5,zorder=1); a.plot(x,y_,m,ms=3.4,color=c,mew=0,label=l,zorder=2)
lm=[-2.1,1.7]; a.plot(lm,lm,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.axhline(0,color='#DDDDDD',lw=.5,zorder=0); a.axvline(0,color='#DDDDDD',lw=.5,zorder=0); a.set_xlim(lm); a.set_ylim(lm); tk=[-2,-1,0,1]; a.set_xticks(tk,['¼','½','1','2']); a.set_yticks(tk,['¼','½','1','2']); a.set_xlabel('Fold effect of a gene family, complete genomes'); a.set_ylabel('Same, draft genomes'); a.legend(loc='upper left',handletextpad=.1)
y=np.arange(5)[::-1]
for s_,dy,cl_,mk_,l in (('fin',.24,nf.FIN,'o','Complete genomes'),('all',0,nf.ISO,'s','Draft genomes'),('newgen',-.24,'#1F8A7D','v','Drafts, genera without a complete genome')): t_=NG[NG.set==s_].set_index('effect').loc[[l_ for l_,_ in lab7]]; nf.forest(b,t_.fold,t_.lo,t_.hi,y+dy,cl_,mk_,label=l)
bands(b,5); one(b); nf.logt(b,'x',[.7,1,1.4,2,3]); b.set_yticks(y,[f'{l_}\n({u_})' for l_,u_ in lab7]); b.tick_params(axis='y',length=0); b.set_ylim(-.6,4.6); b.set_xlabel('Fold change in STR loci'); b.legend(loc='lower left',bbox_to_anchor=(-.62,1.0),ncols=3,columnspacing=.8,handletextpad=.1); fig.text(.01,.955,'a',fontsize=8,fontweight='bold',va='center'); fig.text(.46,.955,'b',fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_4_replication')
