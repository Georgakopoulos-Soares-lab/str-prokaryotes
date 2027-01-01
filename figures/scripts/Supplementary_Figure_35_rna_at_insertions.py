# Supplementary Figure 35: transcription, RNA 5' ends, ribosome footprints and neighbor expression at TIGR02436 insertions
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
from matplotlib.patches import Polygon
r=lambda n:pd.read_csv(f'{INP}/rna_{n}.csv'); A,F,B,C,D,S=r('coverage_and_5p_ends'),r('features').set_index('feature'),r('5p_end_loss'),r('junction_coverage'),r('ribosome_footprints'),r('medians')
HH=150; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH]); V,GR=nf.FIN,'#9A9A9A'; X0,X1=-330,700; rng=np.random.default_rng(1)
arms=[(v.first_base,v.last_base+1) for _,v in F[F.type=='arm'].iterrows()]
g=ax_(16,5,160,8); g.set_xlim(X0,X1); g.set_ylim(0,1); g.axis('off')
for n in ('araD','BT_0352','araA'):
    s,e=max(F.first_base[n],X0),min(F.last_base[n]+1,X1); tip=16 if F.last_base[n]<X1 else 0; g.add_patch(Polygon([(s,.12),(e-tip,.12),(e,.5),(e-tip,.88),(s,.88)],color=V if n=='BT_0352' else '#D3D0E0',lw=0)); g.text((s+e)/2,.48,n if n=='BT_0352' else it(n),ha='center',va='center',fontsize=6.5,color='white' if n=='BT_0352' else nf.INK)
a=ax_(16,14,160,24); a.fill_between(A.position,A.coverage_reads/1000,color='#C9C3E3',lw=0); a.set_xlim(X0,X1); a.set_ylim(0,4.2); a.set_yticks([0,2,4]); a.set_xticklabels([]); a.set_ylabel('Reads per base\n(thousands)')
b=ax_(16,41,160,24); E=np.arange(X0,X1+1,5); h=lambda c:np.histogram(A.position,E,weights=A[c])[0]; b.bar(E[:-1]+2.5,h('native_5p_ends'),5,color=nf.INK,lw=0); b.bar(E[:-1]+2.5,-h('treated_5p_ends_scaled'),5,color=nf.GCc,lw=0); b.axhline(0,color=nf.INK,lw=.4); b.set_xlim(X0,X1); b.set_ylim(-14,44); b.set_yticks([-10,0,20,40],['10','0','20','40']); b.set_ylabel('RNA 5′ ends'); b.set_xlabel('Position from the start of BT_0352 (bases)')
b.text(X0+8,34,'native RNA',fontsize=6); b.text(X0+8,-12,'treated with exonuclease',fontsize=6,color='#15665D')
for x in (g,a,b): [x.axvspan(u,v,color=nf.MAG,alpha=.2,lw=0,zorder=0) for u,v in arms]
a.text(arms[0][0]-6,3.6,'hairpin arm',ha='right',fontsize=6,color=nf.ACC); a.text(arms[1][0]-6,3.6,'hairpin arm',ha='right',fontsize=6,color=nf.ACC)
c=ax_(16,82,62,23); o=B[B.group=='ordinary gene'].log2_loss; c.hist(o.clip(-3.99,3.99),np.arange(-4,4.01,.25),color='#C9C3E3'); c.set_ylim(0,250); c.set_xticks([-4,-2,0,2,4],['≤−4','−2','0','2','4']); c.set_ylabel('Ordinary genes'); c.set_xlabel('Loss of 5′ ends at the stop codon (log$_2$)')
for t,n,y in (('BT_RS06090','BT_1206',235),('BT_RS01720','BT_0352',150)): x=B[B.locus_tag==t].log2_loss.iloc[0]; c.plot([x,x],[0,y],color=nf.MAG,lw=1); c.text(x+.12,y,n,fontsize=6,color=nf.ACC,va='top')
def strip(ax,p,v,col,med,s=4,w=.3):
    ax.scatter(p+rng.uniform(-w,w,len(v)),v,s=s,color=col,alpha=.45,lw=0,zorder=2,rasterized=len(v)>300); m,l,hi=med; ax.vlines(p,l,hi,color=nf.INK,lw=.9,zorder=4); ax.hlines(m,p-.26,p+.26,color=nf.INK,lw=1.3,zorder=4)
md=lambda p,row,grp:tuple(S[(S.panel==p)&(S.row==row)&(S.group==grp)][['median','ci95_low','ci95_high']].iloc[0])
d=ax_(104,82,72,23)
for p,k,gp,col,row in ((0,'copy_upstream','TIGR02436',V,'upstream junction'),(1,'matched_median_upstream','matched genes',GR,'upstream junction'),(2.6,'copy_downstream','TIGR02436',V,'downstream junction'),(3.6,'matched_median_downstream','matched genes',GR,'downstream junction')): strip(d,p,C[k].dropna().values,col,md('c',row,gp))
d.set_xticks([0,1,2.6,3.6],['TIGR02436','matched']*2); d.set_ylim(-.05,1.95); d.set_yticks([0,.5,1,1.5]); d.set_ylabel('Lowest / nearby\ncoverage'); d.text(.5,1.76,'upstream junction',ha='center',fontsize=6); d.text(3.1,1.76,'downstream junction',ha='center',fontsize=6); d.set_xlim(-.6,4.2)
e=ax_(16,119,62,23)
for p,(gp,col,s) in enumerate((('family',V,6),('neighbour',GR,6),('short',GR,2))): strip(e,p,D[D.group==gp].log2_footprints_per_transcript.dropna().values,col,md('d','footprints per transcript',gp),s)
e.set_xticks([0,1,2],['TIGR02436\n(11)','neighbors\n(22)','other short\ngenes (559)']); e.set_ylabel('Ribosome footprints\nper transcript (log$_2$)'); e.set_ylim(-8.6,6.6); e.set_yticks([-8,-4,0,4],['−8','−4','0','4']); e.set_xlim(-.6,2.6)
f=ax_(122,119,54,23); R=['downstream / upstream','upstream gene','downstream gene']; nf.rowbands(f,3); f.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0)
for i,n in enumerate(R):
    for dy,gp,col,m in ((-.17,'TIGR02436',V,'o'),(.17,'other gene',GR,'s')): q=md('e',n,gp); nf.forest(f,[q[0]],[q[1]],[q[2]],[i+dy],col,m,ms=3)
f.set_yticks(range(3),['Downstream /\nupstream gene','Upstream gene','Downstream gene']); f.set_ylim(2.6,-.6); f.set_xlim(-.8,1); f.set_xticks([-.5,0,.5,1],['−0.5','0','0.5','1']); f.tick_params(axis='y',length=0); f.set_xlabel('Expression relative to adjacent genes (log$_2$)')
f.legend([Line2D([],[],marker=m,color=k,ms=3,lw=.8) for m,k in (('o',V),('s',GR))],['TIGR02436 between (72)','other gene between (455)'],loc='lower center',bbox_to_anchor=(.4,1.0),ncols=2)
for l,x,y in (('a',3,3.2),('b',3,77),('c',90,77),('d',3,114),('e',98,114)): fig.text(x/180,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_35_rna_at_insertions')
