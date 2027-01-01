# Supplementary Figure 33: layout, ends and shared history of the insertions
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
from matplotlib.patches import Polygon
r=lambda n:pd.read_csv(f'{INP}/mobility_{n}.csv'); L,E,A,T=r('layout'),r('empty_sites'),r('arm_repeats'),r('insertion_trees')
F={'TIGR02436':(nf.FIN,'o'),'GxxExxY':(nf.GCc,'^'),'DUF559':(nf.MAG,'s')}; N={'TIGR02436':3531,'GxxExxY':1406,'DUF559':728}
HH=112; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
a=ax_(24,6,68,40); a.axis('off')
for y,f in zip((2,1,0),F):
    m=L[(L.family==f)&(L['quantile']==.5)].iloc[0]; q0=m.arm5_bp+m.arm5_to_start_bp; tip=q0+m.gene_bp; r0=tip+m.stop_to_arm3_bp; e=r0+m.arm3_bp
    a.plot([-35,e+35],[y,y],color=nf.INK,lw=.6,zorder=1); a.add_patch(Polygon([[0,y-.16],[0,y+.16],[m.arm5_bp,y]],color='#8A8A8A',lw=0)); a.add_patch(Polygon([[e,y-.16],[e,y+.16],[r0,y]],color='#8A8A8A',lw=0))
    a.add_patch(Polygon([[q0,y-.2],[q0,y+.2],[tip-35,y+.2],[tip,y],[tip-35,y-.2]],color=F[f][0],lw=0)); a.text(q0+m.gene_bp/2-10,y-.01,f'{m.gene_bp:.0f} bp gene',ha='center',va='center',color='white',fontsize=6)
    for x,v,d in ((m.arm5_bp/2,m.arm5_bp,.24),(r0+m.arm3_bp/2,m.arm3_bp,.24),(m.arm5_bp+m.arm5_to_start_bp/2,m.arm5_to_start_bp,-.36),(tip+m.stop_to_arm3_bp/2,m.stop_to_arm3_bp,-.36)): a.text(x,y+d,f'{v:.0f}',ha='center',fontsize=5.6)
    a.text(-48,y,f'{f}\n{N[f]:,} copies',ha='right',va='center',fontsize=6)
a.set_xlim(-40,600); a.set_ylim(-.5,2.5)
b=ax_(113,9,62,33); d=E[(E.family=='TIGR02436')&(E.paired_arms.astype(str)=='True')&(E.inserted_bp<1500)]; B=np.arange(-105,106,10); b.hist(d.start_vs_arm_bp.clip(-100,100),B,color='#C9C3E3',label='Upstream end'); b.hist(d.end_vs_arm_bp.clip(-100,100),B,histtype='step',color=nf.MAG,lw=1,label='Downstream end')
b.set_xticks([-100,-50,0,50,100],['≤−100','−50','0','50','≥100']); b.set_ylabel('TIGR02436 loci'); b.set_xlabel('End of the inserted piece relative to the end of the arm (bp)'); b.legend(loc='upper right'); print(len(d))
c=ax_(14,62,41,38); U=np.arange(1,13); c.axvspan(4.5,9.5,color=nf.ROWB,lw=0,zorder=-2)
for k,f in enumerate(('TIGR02436','GxxExxY')): m=A[A.family==f]; c.bar(U+(k-.5)*.4,100*m.unit.value_counts(normalize=True).reindex(U,fill_value=0),.4,color=F[f][0],label=f'{f} ({len(m):,})')
c.set_xticks(U); c.set_ylim(0,100); c.set_yticks([0,20,40,60,80]); c.text(7,83,'units of STR loci',ha='center',fontsize=5.6); c.set_xlabel('Unit of the repeat in the arm (bp)'); c.set_ylabel('Arms with a repeat (%)'); c.legend(loc='upper left',ncols=2,bbox_to_anchor=(-.02,1.02))
g=ax_(82,62,31,38); nf.rowbands(g,4); g.axvline(100/3,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); R=[('element_vs_protein','Insertion\nand protein'),('arms_vs_protein','Arms\nand protein'),('element_vs_host','Insertion\nand host'),('ribosomal_vs_host','Ribosomal\nproteins\nand host')]
for i,(k,n) in enumerate(R):
    v=100*T[k].values; o=np.argsort(v); off=np.zeros(len(v)); off[o]=np.resize([-.24,-.08,.08],len(v)); [g.plot(x,i+z-.05,F[f][1],color=F[f][0],ms=2.8,mew=0,alpha=.7) for x,f,z in zip(v,T.fam,off)]
    q=np.random.default_rng(0); s=[q.choice(v,len(v)).mean() for _ in range(2000)]; lo,hi=np.percentile(s,[2.5,97.5]); g.hlines(i+.33,lo,hi,color=nf.INK,lw=.9); g.plot(v.mean(),i+.33,'|',color=nf.INK,ms=4.5,mew=1.2); print(k,v.mean().round(1),lo.round(1),hi.round(1))
g.set_yticks(range(4),[n for _,n in R]); g.set_ylim(3.6,-.6); g.set_xlim(28,104); g.set_xticks([40,60,80,100]); g.tick_params(axis='y',length=0); g.set_xlabel('Genome triplets in which\nthe two trees agree (%)')
g.legend([Line2D([],[],marker=F[f][1],ls='',color=F[f][0],ms=3,mew=0) for f in ('TIGR02436','GxxExxY')],['TIGR02436','GxxExxY'],loc='lower center',ncols=2,bbox_to_anchor=(.4,1.0))
h=ax_(130,62,47,38); K=[('≤10',lambda v:(v>=-10)),('11–100',lambda v:(v<-10)&(v>=-100)),('101–300',lambda v:(v<-100)&(v>=-300)),('>300',lambda v:v<-300)]
for k,f in enumerate(F): v=E[E.family==f].flank_overlap_bp; h.bar(np.arange(4)+(k-1)*.27,[100*((j(v))&(v<=30)).sum()/len(v) for _,j in K],.27,color=F[f][0],label=f'{f} ({len(v)} loci)')
h.set_xticks(range(4),[n for n,_ in K]); h.set_ylim(0,58); h.set_ylabel('Loci (%)'); h.set_xlabel('Sequence between the flanks in a\nstrain without the insertion (bp)'); h.legend(loc='upper right')
for l,x,y in (('a',3,3.2),('b',101,3.2),('c',3,55),('d',64,55),('e',119,55)): fig.text(x/180,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_33_insertion_as_a_unit')
