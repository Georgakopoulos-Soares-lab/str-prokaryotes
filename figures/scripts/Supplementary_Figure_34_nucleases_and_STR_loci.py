# Supplementary Figure 34: structures of GxxExxY and DUF559 proteins, and the three families in one regression
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
r=lambda n:pd.read_csv(f'{INP}/mobility_{n}.csv'); M,Q,J=r('tm_scores'),r('residues'),r('regression')
F={'TIGR02436':(nf.FIN,'o'),'GxxExxY':(nf.GCc,'^'),'DUF559':(nf.MAG,'s')}
HH=130; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
a=ax_(34,26,112,34); V=M.iloc[:,1:].values.astype(float); cm=LinearSegmentedColormap.from_list('v',['#FFFFFF','#A9A3C9',nf.FIN]); im=a.imshow(np.ma.masked_invalid(V),cmap=cm,vmin=.25,vmax=1,aspect='auto')
for i in range(6):
    for j in range(13):
        if V[i,j]==V[i,j]: a.text(j,i,f'{V[i,j]:.2f}',ha='center',va='center',fontsize=5.6,color='white' if V[i,j]>.74 else nf.INK)
name=lambda s:s if 'DDH964' in s else s.split()[0]+' '+it(s.split()[1]); R=[name(s) for s in M['index']]; a.set_yticks(range(6),R); a.set_xticks(range(13),R+['Cas4 (4IC1)','λ exonuclease (3SYY)','Hjc resolvase (2WCZ)','Vsr (1VSR)','I-Bth0305I (3R3P)','DUF559 protein (3HRL)','TIGR02436 (2RLD)'],rotation=38,ha='left',rotation_mode='anchor'); a.xaxis.tick_top(); a.tick_params(length=0); [s.set_visible(False) for s in a.spines.values()]; a.axhline(2.5,color='white',lw=2); a.axvline(5.5,color='white',lw=3); a.axvline(2.5,color='white',lw=1.5)
k=ax_(168,26,3,34); cb=fig.colorbar(im,cax=k); cb.outline.set_visible(False); cb.set_ticks([.25,.5,.75,1]); cb.set_label('TM-score')
b=ax_(8,73,82,48); b.axis('off'); b.set_xlim(0,82); b.set_ylim(48,0)
def table(y,mod,cols,refs):
    q=Q[Q.model==mod]; b.text(0,y,name(mod),fontsize=6,fontweight='bold',va='center'); 
    for j,c in enumerate(cols): b.text(37+j*8,y,q.iloc[0][c].split(':')[0],ha='center',va='center',fontsize=6,fontweight='bold')
    b.plot([0,81],[y+2.4]*2,color=nf.INK,lw=.5)
    for i,(s,n) in enumerate(refs):
        z=q[q.solved_structure==s].iloc[0]; yy=y+5+i*4; b.text(0,yy,n,fontsize=6,va='center')
        for j,c in enumerate(cols):
            u,v=z[c].split(':'); same=u[0]==v[0]; v='–' if v=='-' else v
            if same: b.add_patch(nf.Rectangle((37+j*8-3.6,yy-1.7),7.2,3.4,color='#D9D5EB',lw=0))
            b.text(37+j*8,yy,v,ha='center',va='center',fontsize=6)
table(3,'GxxExxY DDH964',['column_28','column_68','column_78','column_80','column_92','column_96'],[('Cas4 SSO0001 4ic1','Cas4'),('lambda exonuclease 3syy','λ exonuclease'),('Vsr 1vsr','Vsr'),('I-Bth0305I homing nuclease 3r3p','I-Bth0305I')])
table(26,'DUF559 Methylocaldum',['column_25','column_54','column_65','column_67','column_71','column_80'],[('Cas4 SSO0001 4ic1','Cas4'),('lambda exonuclease 3syy','λ exonuclease'),('Vsr 1vsr','Vsr'),('I-Bth0305I homing nuclease 3r3p','I-Bth0305I')])
g=ax_(122,72,54,46); O=[('Each family alone','alone'),('Three families together','joint'),('and gene content','joint, gene content'),('and transposases','joint, gene content and transposases'),('Complete genomes','joint, complete genomes'),('Draft genomes','joint, draft genomes'),('Bacteroidota','joint, Bacteroidota only'),('Other phyla','joint, without Bacteroidota')]; nf.rowbands(g,8)
for i,(n,m) in enumerate(O):
    d=J[(J.model==m)&(J.outcome=='y_arrays')]
    for o,t in ((-.25,'TIGR02436'),(0,'GxxExxY'),(.25,'DUF559')):
        q=d[d.term==(t if t!='DUF559' else 'DUF559 (either name)')].iloc[-1]; nf.forest(g,[q.fold],[q.lo],[q.hi],[i+o],*F[t],fill=[q.lo>1 or q.hi<1],ms=3)
g.set_yticks(range(8),[f'{n}\n({int(J[J.model==m].n.iloc[0]):,})' for n,m in O]); g.set_ylim(7.6,-.6); nf.logt(g,'x',[1,1.5,2,3]); g.set_xlim(.92,3.2); one(g); g.tick_params(axis='y',length=0); g.set_xlabel('STR loci in species with the family (fold)')
g.legend([Line2D([],[],marker=F[f][1],ls='-',lw=.8,color=F[f][0],ms=3) for f in F],list(F),loc='lower center',ncols=3,bbox_to_anchor=(.45,1.0))
for l,x,y in (('a',3,3.2),('b',3,69),('c',93,69)): fig.text(x/180,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_34_nucleases_and_STR_loci')
