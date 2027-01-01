# Supplementary Figure 7: number and length of repeats between strains of one species
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_7_strains')); PR=['Genome size','Toxin-antitoxin','Restriction-modification','Transposase, integrase','Phage']; PN=['Genome size','Toxin–antitoxin genes','Restriction–modification genes','Transposase, integrase genes','Phage genes']
HH=62; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); yb=np.arange(5)[::-1]; sm_=pd.concat([DONE[c][2] for c in CASES])
for j,(o,t) in enumerate((('Number of arrays','Number of STR loci'),('Units, 1–4 bp repeats','Units, 1–4 bp'),('Units, 5–9 bp repeats','Units, 5–9 bp'))):
    a=fig.add_axes([.19+j*.145,.23,.13,.62]); q=MT[MT.outcome==o].set_index('pred').loc[PR]
    for yy_,p in zip(yb,PR): v=sm_[(sm_.outcome==o)&(sm_.pred==p)].b.values; a.plot(v,np.full(len(v),yy_)-.24,'|',ms=4,color='#A9A6B4',mew=.7,zorder=1)
    nf.forest(a,q.b,q.lo,q.hi,yb,nf.ACC,'D',fill=(q.p<.05).values); a.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_xlim(-.75,.98); a.set_xticks([-.5,0,.5]); a.set_ylim(-.6,4.6); a.set_title(t); a.tick_params(axis='y',length=0); a.set_yticks(yb,PN if j==0 else [])
    if j==0: nf.letter(a,'a',dx=-90,dy=6)
    if j==1: a.set_xlabel('Effect (s.d. per s.d.)')
fig.legend([Line2D([],[],marker='D',color=nf.ACC,ms=3.4,lw=.8),Line2D([],[],marker='|',ls='',color='#A9A6B4',ms=5,mew=.7)],['combined','single species'],loc='lower left',bbox_to_anchor=(.02,.0),ncols=1)
e=fig.add_axes([.80,.23,.185,.62]); ol=['Number of arrays','Number of G/C tracts','Units, 5–9 bp repeats','Units, 1–4 bp repeats']
for i,o in enumerate(ol): v=np.sort(H2[o].dropna().values)*100; e.plot(v,3-i+np.linspace(-.22,.22,len(v)),'o',ms=2.6,mfc='white',mec=nf.FIN,mew=.6); e.plot([np.median(v)]*2,[3-i-.33,3-i+.33],color=nf.INK,lw=1.2)
e.set_yticks(range(4),['Number of STR loci','Number of G/C tracts','Units, 5–9 bp','Units, 1–4 bp'][::-1]); e.tick_params(axis='y',length=0); e.set_xlim(0,102); e.set_xlabel('Variance between strains\nexplained by ancestry (%)'); e.set_ylim(-.6,3.6); nf.letter(e,'b',dx=-66,dy=6)
finish(fig,'Supplementary_Figure_7_strains')
