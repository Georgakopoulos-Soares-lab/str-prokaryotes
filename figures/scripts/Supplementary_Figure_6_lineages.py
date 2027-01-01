# Supplementary Figure 6: array content of orders
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_6_lineages'))
# S3 lineages
AL['grp']=np.where(AL.layer=='Finished','Finished','Drafts'); O3=AL.groupby(['domain','phylum','order','grp']).e.agg(['mean','size','sem']).unstack('grp'); O3=O3[(O3['size']['Finished']>=15)&(O3['size']['Drafts']>=15)]; O3=O3.reset_index(); mF,mD=O3['mean']['Finished'],O3['mean']['Drafts']; rho=stats.spearmanr(mF,mD).statistic; print('orders',len(O3),'rho',rho)
fig=plt.figure(figsize=(nf.W,100*nf.MM)); a=fig.add_axes([.08,.12,.34,.8]); b=fig.add_axes([.63,.12,.355,.8]); a.scatter(2**mF,2**mD,s=8,color='#655D8A',alpha=.8,lw=0); lm=[.08,24]; a.plot(lm,lm,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(a,'x',[.1,.3,1,3,10]); nf.logt(a,'y',[.1,.3,1,3,10]); a.set_xlim(lm); a.set_ylim(lm); a.set_xlabel('STR loci over expectation, complete genomes'); a.set_ylabel('STR loci over expectation, drafts of other species'); a.text(.04,.97,f'{len(O3)} orders\nSpearman ρ = {rho:.2f}',transform=a.transAxes,va='top',fontsize=6)
al=(mF*O3['size']['Finished']+mD*O3['size']['Drafts'])/(O3['size']['Finished']+O3['size']['Drafts']); ix=np.r_[np.argsort(-al.values)[:12],np.argsort(-al.values)[-12:]]; y=np.r_[np.arange(12)[::-1]+13.2,np.arange(12)[::-1]]
for g_,dy,cl_,mk_ in (('Finished',.16,nf.FIN,'o'),('Drafts',-.16,nf.ISO,'s')): v1=O3['mean'][g_].values[ix]; s_=O3['sem'][g_].values[ix]; nf.forest(b,2**v1,2**(v1-1.96*s_),2**(v1+1.96*s_),y+dy,cl_,mk_,label='Complete genomes' if g_=='Finished' else 'Drafts of other species')
b.set_yticks(y,[f"{O3['order'].values[i]} ({O3['size']['Finished'].values[i]:.0f}; {O3['size']['Drafts'].values[i]:.0f})" for i in ix]); b.tick_params(axis='y',length=0); one(b); nf.logt(b,'x',[.1,.3,1,3,10]); b.set_ylim(-.7,25); b.set_xlabel('STR loci over expectation from size and GC content'); b.legend(loc='lower left',bbox_to_anchor=(-.2,1.0),ncols=2); b.axhline(12.1,color='#CCCCCC',lw=.6)
nf.letter(a,'a',dx=-24); nf.letter(b,'b',dx=-120)
finish(fig,'Supplementary_Figure_6_lineages')
