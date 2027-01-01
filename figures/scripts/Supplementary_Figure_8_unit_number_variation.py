# Supplementary Figure 8: unit number and its variation
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_6_unit_number_variation'))
UC=dict(zip(range(2,10),['#BDB7E0','#7A70BB','#3B2F63','#F5B9BD','#E9808A','#D04457','#8E2436','#1F8A7D'])); UM=dict(zip(range(2,10),['o','s','^','D','v','P','X','*']))
# --- Figure 3
fig=plt.figure(figsize=(nf.W,125*nf.MM)); gs_=fig.add_gridspec(2,2,left=.075,right=.985,top=.90,bottom=.085,wspace=.3,hspace=.62); a,b,c_,d_=[fig.add_subplot(gs_[i//2,i%2]) for i in range(4)]
for u in range(2,10): t=US[(US.unit==u)&(US.copies<=20)&(US.raw_obs>=20)]; a.plot(t.copies,t.survival,color=UC[u],marker=UM[u],ms=4.4 if u==8 else 2.8,lw=.8,ls='--' if u==8 else '-',mfc='none' if u==8 else UC[u],mew=.6,label=f'{u} bp')
nf.logt(a,'y',[1e-6,1e-5,1e-4,1e-3,1e-2,.1,1],['10$^{-6}$','10$^{-5}$','10$^{-4}$','10$^{-3}$','0.01','0.1','1']); a.set_ylim(1e-6,1.5); a.set_xlabel('Number of units, at least'); a.set_ylabel('Share of STRs with ≥3 units'); a.set_xticks([3,5,10,15,20]); a.legend(ncols=8,loc='lower left',bbox_to_anchor=(-.02,1.01),handlelength=1.1,columnspacing=.7,title='Unit length',title_fontsize=6,alignment='left')
for l,cc,m_ in (('A/T',nf.ATc,'o'),('G/C',nf.GCc,'s')): t=HX[(HX.bases==l)&(HX.len<=20)]; b.fill_between(t.len,t.lo,t.hi,color=cc,alpha=.2,lw=0); b.plot(t.len,t.ratio,color=cc,marker=m_,ms=2.8,lw=.9,label=f'{l} tracts')
b.axhline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(b,'y',[.1,1,10,100]); b.set_xticks([4,8,12,16,20]); b.set_xlabel('Tract length (bp, exact)'); b.set_ylabel('Single-base tracts,\nobserved / expected'); b.legend(loc='upper left')
for l,cc,m_,nm_ in (('2 bp',UC[3],'s','2 bp units'),('3 bp',UC[4],'^','3 bp units'),('6 bp',UC[6],'v','6 bp units'),('7 bp',UC[8],'P','7 bp units'),('A/T',nf.ATc,'o','A/T tracts'),('G/C',nf.GCc,'D','G/C tracts')):
    s_=POLY[(POLY.cl==l)&(POLY.n>=40)]; c_.errorbar(s_.copies,100*s_.p,yerr=[100*(s_.p-s_.lo),100*(s_.hi-s_.p)],color=cc,marker=m_,ms=2.8,lw=.8,elinewidth=.6,label=nm_)
nf.logt(c_,'y',[.1,1,10,100]); c_.set_xticks([4,6,8,10,12,14,16]); c_.set_xlabel('Units in the common allele'); c_.set_ylabel('Tracts that vary within species (%)'); c_.legend(loc='lower left',bbox_to_anchor=(-.02,1.01),ncols=3,handlelength=1.1,columnspacing=1.2)
y=np.arange(4)[::-1]; nf.forest(d_,100*DIR.share_longer,100*DIR.lo,100*DIR.hi,y,'#444444','o'); d_.axvline(50,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); d_.set_yticks(y,[f'{k_}\n(n = {n:,})' for k_,n in zip(['A/T tracts','G/C tracts','2–4 bp units','5–9 bp units'],DIR.n)]); d_.tick_params(axis='y',length=0); d_.set_xlim(0,100); d_.set_ylim(-.6,3.6); d_.set_xlabel('Rare allele longer than common allele (%)')
for x_,l,dx,dy in ((a,'a',-24,14),(b,'b',-24,14),(c_,'c',-24,14),(d_,'d',-24,14)): nf.letter(x_,l,dx=dx,dy=dy)
finish(fig,'Supplementary_Figure_8_unit_number_variation')
