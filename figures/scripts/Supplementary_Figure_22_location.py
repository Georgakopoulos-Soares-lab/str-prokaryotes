# Supplementary Figure 22: repeats in and between genes
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'
import pickle,glob,numpy as np,pandas as pd,matplotlib as mpl,matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.patches import Rectangle
import natfig as nf,ribbon
nf.style(); MM=nf.MM; H=164; INK=nf.INK; X6,RA,E1,E2=pickle.load(open(N+'/scr/fig5in.pkl','rb')); REP='#E35D6A'
fig=plt.figure(figsize=(180*MM,H*MM))
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
def lab(l,x,y): fig.text(x/180,1-y/H,l,fontsize=8,fontweight='bold',va='center')
def one(a): a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.tick_params(axis='y',length=0)
SH=[('A/T tract','A/T\ntract'),('G/C tract','G/C\ntract'),('2 or 4 bp unit','2 or 4'),('3 bp unit','3'),('5, 7 or 8 bp unit','5, 7, 8'),('6 or 9 bp unit','6 or 9')]
# a
a=ax_(35,7,36,20); q=X6['Fig6a']; y=[2,1,0]
for i,c in enumerate((nf.GCc,nf.ISO,nf.FIN)): nf.forest(a,q.ratio[i:i+1],q.lo[i:i+1],q.hi[i:i+1],[y[i]],c)
nf.logt(a,'x',[.1,.3,1,3]); a.set_xlim(.07,3.8); a.set_yticks(y,['G/C tracts','4, 5, 7, 8 bp units','3, 6, 9 bp units']); a.set_ylim(-.6,2.6); one(a); a.set_xlabel('Rate in genes / between genes')
# b
b=ax_(35,42,36,22); q=X6['Fig6b']
b.axhline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.plot(q.position_percent,q.gc_tracts/q.gc_tracts.mean(),'o-',color=nf.GCc,ms=2.6,label='G/C tracts'); b.plot(q.position_percent,q.units_4578/q.units_4578.mean(),'s-',color=nf.ISO,ms=2.4,label='4, 5, 7, 8 bp units'); b.legend(loc='upper center',bbox_to_anchor=(.55,1.04)); b.set_xlim(0,100); b.set_xlabel('Position in gene (% of length)'); b.set_ylabel('Relative to\naverage'); b.set_ylim(.75,1.85)
# c
c=ax_(35,79,36,26); q=X6['Fig6d']; rr=[('array, 5–9 bp unit','Arrays'),('G/C tract','G/C tracts'),('A/T tract','A/T tracts'),('2 or 4 bp unit','2 or 4 bp units')]; names=list(q['repeat'].unique()); rr=[(next(n for n in names if n.startswith(k[:5])),l) for k,l in rr]
for i,(k,l) in enumerate(rr):
    for g,col,m,ll in (('convergent',nf.FIN,'o','gene ends only'),('same',nf.GREY,'^','one of each'),('divergent',nf.MAG,'s','promoters only')):
        z=q[(q['repeat']==k)&q['gap'].str.startswith(g)].iloc[0]; nf.forest(c,[z.ratio],[z.lo],[z.hi],[3-i],col,m,label=ll if i==0 else None)
nf.logt(c,'x',[.5,1,2],['0.5','1','2']); c.set_xlim(.42,2.4); c.set_ylim(-.6,3.6); c.set_yticks([3,2,1,0],[l for _,l in rr]); one(c); c.set_xlabel('Between genes, observed / expected'); h_,l_=c.get_legend_handles_labels(); c.legend(h_,l_,loc='upper center',bbox_to_anchor=(.22,-.33),ncols=3,handletextpad=.1,columnspacing=.8)
# d
q=X6['Fig6c']; P_=q.pivot(index='class',columns='repeat',values='ratio')[[k for k,_ in SH]]; Lo=q.pivot(index='class',columns='repeat',values='lo'); Hi=q.pivot(index='class',columns='repeat',values='hi'); od=P_.sort_values('G/C tract',ascending=False).index
NM={'Hypothetical or uncharacterized':'Hypothetical','Pili, adhesins, autotransporters':'Pili, adhesins','Replication, repair, recombination':'Replication, repair','Regulators, signaling':'Regulators, signaling','Other lipoproteins, membrane':'Other membrane','Outer membrane receptors, iron uptake':'Outer membrane, iron uptake','Sugar polymers: LPS, capsule':'LPS, capsule'}
d=ax_(112,16,56,96); cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#FFFFFF','#B7B0DD','#3B2F63']); nr=Normalize(-2,2); Z=np.log2(P_.loc[od].values.astype(float)); d.imshow(Z,cmap=cm,norm=nr,aspect='auto')
for i,k in enumerate(od):
    for j,(r_,_) in enumerate(SH):
        v=P_.loc[k,r_]; sg=Lo.loc[k,r_]>1 or Hi.loc[k,r_]<1; t=f'{v:.1f}' if v>=.995 else f'{v:.2f}'[1:]; dark=abs(Z[i,j])>1.15; d.text(j,i,t,ha='center',va='center',fontsize=5.6,fontweight='bold' if sg else 'normal',color='white' if dark else (INK if sg else '#6B6B6B'))
d.set_yticks(range(len(od)),[NM.get(k,k) for k in od]); d.set_xticks(range(6),[l for _,l in SH]); d.xaxis.tick_top(); d.tick_params(length=0); [s.set_visible(False) for s in d.spines.values()]
fig.text((112+56*4/6)/180,1-6.2/H,'Unit length (bp)',ha='center',va='center',fontsize=6); d.annotate('',(2-.45,-2.0),(5.45,-2.0),xycoords='data',annotation_clip=False,arrowprops=dict(arrowstyle='-',lw=.5,color=INK))
cax=ax_(171,70,2.2,36); cb=fig.colorbar(mpl.cm.ScalarMappable(nr,cm),cax=cax); cb.set_ticks([-2,-1,0,1,2],labels=['¼','½','1','2','4']); cb.outline.set_visible(False); fig.text(171/180,1-66.2/H,'obs. /\nexp.',fontsize=6,va='center')
# e
gn=['Type I, specificity','Type I, methylase','Type I, nuclease','Type III, methylase','Type III, nuclease','Type II, cytosine methylase','Type II, nuclease','Type IV']; yl=['Type I, specificity subunit','Type I, methylase subunit','Type I, nuclease subunit','Type III, methylase','Type III, nuclease','Cytosine methylases','Type II, nuclease','Type IV, nuclease']; yy=np.array([8.6,7.6,6.6,5.2,4.2,2.8,1.8,.8])
for j,(l,c_,t_) in enumerate((('G/C tract',nf.GCc,'G/C tracts'),('all frame-shifting',nf.ISO,'All frame-shifting repeats'))):
    e=ax_(35+j*37,128,33,29); z=X6['Fig6e']; z=z[z['repeat']==l].set_index('subunit').loc[gn]; nf.forest(e,z.ratio,np.maximum(z.lo,.05),z.hi,yy,c_,fill=((z.lo>1)|(z.hi<1)).values); nf.logt(e,'x',[.1,.3,1,3]); e.set_xlim(.05,9); e.set_ylim(.2,9.3); e.set_yticks(yy,yl if j==0 else []); one(e); e.set_title(t_,loc='center',fontsize=6); e.set_xlabel('Observed / expected')
for l,x,y in (('a',2,5),('b',2,40),('c',2,76),('d',82,5),('e',2,122)): lab(l,x,y)
finish(fig,'Supplementary_Figure_22_location')
