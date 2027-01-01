# Supplementary Figure 32: relatives of TIGR02436 and GxxExxY proteins in distant hosts
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
r=lambda n:pd.read_csv(f'{INP}/mobility_{n}.csv'); T,C,K=r('transfers'),r('closest_relative'),r('trees')
F={'TIGR02436':(nf.FIN,'o'),'GxxExxY':(nf.GCc,'^'),'DUF559':(nf.MAG,'s')}; sty=lambda f:F.get(f,(nf.INK,'D') if f.startswith('IS') else (nf.GREY,'D'))
HH=72; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
for x,f in ((12,'TIGR02436'),(43,'GxxExxY')):
    a=ax_(x,9,27,50); d=T[T.family==f]; c,m=F[f]; s=d.same_neighbours
    a.plot([40,95],[40,95],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.scatter(d.ribosomal_identity[~s],d.protein_identity[~s],s=7,marker=m,color=c,alpha=.45,lw=0); a.scatter(d.ribosomal_identity[s],d.protein_identity[s],s=9,marker=m,facecolor='white',edgecolor=c,lw=.6,zorder=3)
    a.set_xlim(42,66); a.set_ylim(48,95); a.set_xticks([45,55,65]); a.set_yticks([50,60,70,80,90]); a.set_title(f'{f} ({len(d)})'); a.set_xlabel('Ribosomal protein\nidentity of hosts (%)')
    if x==12: a.set_ylabel('Protein identity (%)')
    else: a.set_yticklabels([])
a.legend([Line2D([],[],marker='^',ls='',color=nf.GCc,ms=3.4,mew=0),Line2D([],[],marker='^',ls='',mfc='white',mec=nf.GCc,ms=3.4,mew=.6)],['different neighbors','same neighbors'],loc='upper right',bbox_to_anchor=(1.03,1.0),fontsize=5.6)
nm=lambda f:f+' transposase' if f.startswith('IS') else f
b=ax_(95,9,27,50); nf.rowbands(b,len(C))
for i,q in enumerate(C.itertuples()):
    c,m=sty(q.fam); nf.forest(b,[100*q.best_other_phylum],[100*q.lo],[100*q.hi],[i],c,m); b.text(43.5,i,f'{q.n:,}',fontsize=5.6,va='center')
b.set_yticks(range(len(C)),map(nm,C.fam)); b.set_ylim(len(C)-.4,-.6); b.set_xlim(0,42); b.set_xticks([0,10,20,30,40]); b.tick_params(axis='y',length=0); b.set_xlabel('Closest relative in\nanother phylum (%)')
o=['TIGR02436','GxxExxY','DUF559','IS630','IS200','IS66B','rpL17','rpL18','rpL19','rpL20','rpS11','rpS13']; g=ax_(151,9,27,50); nf.rowbands(g,len(o)); g.axvline(100/3,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0)
for i,f in enumerate(o):
    c,m=sty(f); v=100*K[K.fam==f].triplet.values; g.plot(v,[i]*len(v),m,ms=3,color=c,alpha=.45,mew=0); g.plot([v.mean()]*2,[i-.32,i+.32],color=c,lw=1.3)
g.set_yticks(range(len(o)),map(nm,o)); g.set_ylim(len(o)-.4,-.6); g.set_xlim(30,85); g.set_xticks([40,60,80]); g.tick_params(axis='y',length=0); g.set_xlabel('Species triplets that agree\nwith the host tree (%)')
for l,x in (('a',3),('b',73),('c',129)): fig.text(x/180,1-3.2/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_32_transfer_between_hosts')
