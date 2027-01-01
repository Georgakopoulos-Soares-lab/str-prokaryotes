# Supplementary Figure 24: gene families and growth
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_24_families_and_growth'))
fig=plt.figure(figsize=(nf.W,88*nf.MM)); a=fig.add_axes([.235,.13,.27,.80]); n_=len(F5c); y=np.r_[np.arange(9)+7,np.arange(n_-9)][::-1] if n_==15 else np.arange(n_)[::-1]; y=[]; k=n_; 
for i in range(n_): y.append(k-i-(0.7 if F5c.kind[i]=='p' else 0))
nf.forest(a,F5c.ratio,np.maximum(F5c.ratio-1.96*F5c.se,.15),F5c.ratio+1.96*F5c.se,y,nf.GCc,fill=(F5c.q<.05).values); nf.logt(a,'x',[.25,.5,1,2,4],['0.25','0.5','1','2','4']); a.set_xlim(.18,7); a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_yticks(y,[f'{n} ({o})' for n,o in zip(F5c.name,F5c.obs)]); a.tick_params(axis='y',length=0); a.set_xlabel('G/C tracts, observed / expected'); a.text(-.02,(y[8]+y[9])/2 if n_==15 else 0,'',transform=a.get_yaxis_transform())
b=fig.add_axes([.70,.13,.285,.68]); L=[('Ribosomal protein genes','ribosomal protein genes','per Mb'),('Phage genes','Phage','bp per Mb'),('A/T tracts','A/T tract','vs composition'),('G/C tracts','G/C tract','vs composition'),('2 or 4 bp units','2 or 4 bp unit','vs composition'),('3 bp units','3 bp unit','vs composition'),('5, 7 or 8 bp units','5, 7 or 8 bp unit','vs composition'),('6 or 9 bp units','6 or 9 bp unit','vs composition'),('STR loci','array, 5–9 bp unit','per Mb')]
for j,(g_,c_,m_) in enumerate((('fast',nf.MAG,'o'),('middle',nf.GREY,'^'),('slow',nf.FIN,'s'))):
    q=GRW[GRW.group==g_].set_index(['what','how']); r=np.array([q.loc[(w_,h_)][['late_early','lo','hi']].values.astype(float) for _,w_,h_ in L]); nf.forest(b,r[:,0],r[:,1],r[:,2],np.arange(9)[::-1]+.26-.26*j,c_,m_,ms=2.9,fill=(r[:,1]>1)|(r[:,2]<1),label=f'{g_} ({int(q.species.iloc[0])} species, median {q.median_doubling_h.iloc[0]:.1f} h)')
nf.logt(b,'x',[.25,.5,1,2],['0.25','0.5','1','2']); b.set_xlim(.15,3.2); b.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(range(9),[l[0] for l in L][::-1]); b.tick_params(axis='y',length=0); b.set_ylim(-.6,8.6); b.set_xlabel('Late-replicating third / early third')
from matplotlib.lines import Line2D
b.legend([Line2D([],[],marker=m_,color=c_,ms=3,lw=.8) for c_,m_ in ((nf.MAG,'o'),(nf.GREY,'^'),(nf.FIN,'s'))],[f"{g_}: {int(GRW[GRW.group==g_].species.iloc[0])} species, median {GRW[GRW.group==g_].median_doubling_h.iloc[0]:.1f} h" for g_ in ('fast','middle','slow')],loc='lower left',bbox_to_anchor=(-.02,1.0),title='Predicted doubling time',title_fontsize=6,alignment='left')
fig.text(.006,.965,'a',fontsize=8,fontweight='bold'); fig.text(.545,.965,'b',fontsize=8,fontweight='bold')
finish(fig,'Supplementary_Figure_24_families_and_growth')
