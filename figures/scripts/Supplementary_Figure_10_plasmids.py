# Supplementary Figure 10: plasmids
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_10_plasmids'))
fig=plt.figure(figsize=(nf.W,68*nf.MM)); g_=fig.add_gridspec(1,2,left=.2,right=.985,top=.87,bottom=.16,wspace=.62); a,b=[fig.add_subplot(g_[i]) for i in (0,1)]; P3=PLR.reset_index(drop=True); lab=['All STRs, per Mb','All STRs, obs/exp','Single-base ≥10 bp, per Mb','Single-base ≥10 bp, obs/exp','2–4 bp units, per Mb','2–4 bp units, obs/exp','5–9 bp units, per Mb','STR loci (5–9 bp, ≥4 units), per Mb']; y=np.arange(8)[::-1]; CD='#5A4F9E'; CO='#B3364A'
k=np.array(['obs/exp' in l for l in lab]); nf.forest(a,P3.ratio[~k],P3.lo[~k],P3.hi[~k],y[~k],CD,'o'); nf.forest(a,P3.ratio[k],P3.lo[k],P3.hi[k],y[k],CO,'s'); a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(a,'x',[.7,1,1.5,2,2.5]); a.set_yticks(y,lab); a.tick_params(axis='y',length=0); a.set_xlabel('Plasmid / chromosome')
R3=pd.concat([PSZ,PTP.assign(**{'class':PTP['class'].map({False:'Linear',True:'Circular'})})]).reset_index(drop=True); y=np.r_[5.4,4.4,3.4,2.4,1,0]
for v2,dy,mk_,cc,lb in (('dens',.15,'o',CD,'Per Mb'),('oe',-.15,'s',CO,'Observed / expected')): nf.forest(b,R3[v2],R3[v2+'_lo'],R3[v2+'_hi'],y+dy,cc,mk_,label=lb)
b.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(y,[f'{str(k_).replace("-","–").replace(">","Over ")} ({n:,})' for k_,n in zip(R3['class'],R3.plasmids)]); b.tick_params(axis='y',length=0); b.set_xlim(.62,1.03); b.set_xlabel('Plasmid / chromosome, all STRs'); b.legend(loc='lower left',bbox_to_anchor=(-.02,1.01),ncols=2)
nf.letter(a,'a',dx=-92); nf.letter(b,'b',dx=-72)
finish(fig,'Supplementary_Figure_10_plasmids')
