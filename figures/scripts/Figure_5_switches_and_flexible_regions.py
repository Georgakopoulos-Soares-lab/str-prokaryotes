# Figure 5: repeats switch surface genes and vary in flexible protein regions
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *

import matplotlib as mpl,ribbon
from matplotlib.patches import Rectangle
globals().update(load('Figure_8_switching')); N=INP+'/ncbi'; PROT=pickle.load(open(INP+'/example_proteins.pkl','rb')); getp=lambda k,acc: PROT[k,acc]; X6,RA,E1,E2=pickle.load(open(N+'/scr/fig5in.pkl','rb')); REP='#E35D6A'; INK=nf.INK
H=196; fig=plt.figure(figsize=(180*nf.MM,H*nf.MM))
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
# a: does the reading frame decide whether the gene is intact
b=ax_(14,9,45,54); bins=np.linspace(0,1,21); b.hist(ob,bins=bins,color=nf.FIN,rwidth=.88); b.set_xlabel('Difference between reading frames in the\nshare of strains with an intact gene'); b.set_ylabel('Repeat loci'); b.text(.03,.95,f'{len(ob)} loci in genes of 12 species\n{100*np.mean(np.array(ob)>=.8):.0f}% at 0.8 or more\n(shuffled frames: {100*np.mean(nu):.2f}%)',transform=b.transAxes,va='top',fontsize=6); b.set_xlim(0,1.0)
# b: twelve switched genes
c=ax_(126,9,50,54); NM=['Pilus adhesin PilC','Hemoglobin receptor HupA','DNA methyltransferase','Acyltransferase','Phosphoethanolamine transferase','Type I restriction enzyme','GDP-mannose dehydratase','Adhesin YadE','Type III effector XopAP','Type III effector XopY','LprI family protein','PPE family protein']
for i in range(12):
    q=SB[SB.row==i]; yy_=11-i; s=3+34*np.sqrt(q.strains/q.strains.sum()); on=q.share_on>=.5; c.plot([q.units.min(),q.units.max()],[yy_]*2,color=nf.LG,lw=.6,zorder=0); c.scatter(q.units[on],[yy_]*on.sum(),s=s[on],color=nf.FIN,lw=.5,zorder=2); c.scatter(q.units[~on],[yy_]*(~on).sum(),s=s[~on],facecolor='white',edgecolor=nf.MAG,lw=.8,zorder=2)
c.set_yticks(range(12),[f'{n}, '+it(SH[p.case])+f' ({p.unit})' for n,p in zip(NM,PK.itertuples())][::-1]); c.tick_params(axis='y',length=0); c.set_ylim(-.7,11.7); c.set_xlim(1.5,29); c.set_xlabel('Units in the repeat'); c.scatter([],[],s=16,color=nf.FIN,label='gene intact'); c.scatter([],[],s=16,facecolor='white',edgecolor=nf.MAG,lw=.8,label='gene disrupted'); c.legend(loc='lower right',bbox_to_anchor=(1.02,1.0),ncols=2)
# c: variable frame-shifting repeats by gene class
d=ax_(40,84,40,56); q=VC[VC.exp>=4.5]; yq=np.arange(len(q))[::-1]; sig=(q.lo>1)|(q.hi<1); nf.forest(d,q.ratio,np.maximum(q.lo,.06),q.hi,yq,nf.FIN,fill=sig.values); nf.logt(d,'x',[.1,.3,1,3,10],['0.1','0.3','1','3','10']); d.set_xlim(.05,11); cut=(q.lo<.06).values; d.plot(np.full(cut.sum(),.056),yq[cut],'<',ms=2.6,color=nf.FIN,mew=0,clip_on=False); d.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nm={'Hypothetical or uncharacterized':'Hypothetical protein','Restriction-modification':'Restriction–modification','Pili, adhesins, autotransporters':'Pili, adhesins','Sugar polymers: LPS, capsule':'LPS, capsule','Replication, repair, recombination':'Replication, repair','Cell wall, division':'Cell wall, division'}; d.set_yticks(yq,[f'{nm.get(k,k)} ({o})' for k,o in zip(q.cls,q.obs)]); d.tick_params(axis='y',length=0); d.set_ylim(-.7,len(q)-.3); d.set_xlabel('Variable repeats,\nobserved / expected')
# d: share of repeats in flexible parts
f=ax_(124,84,52,56); ysp=[11,10,9,8,7,6,4,3,1.6,.6]; RL=[('G/C tract','G/C tracts'),('A/T tract','A/T tracts'),('2 or 4 bp unit','2 or 4 bp units'),('5, 7 or 8 bp unit','5, 7, 8 bp units'),('3 bp unit','3 bp units'),('6 or 9 bp unit','6 or 9 bp units')]; CLC={'G/C tract':nf.GCc,'A/T tract':nf.ATc,'2 or 4 bp unit':nf.ISO,'5, 7 or 8 bp unit':nf.ISO,'3 bp unit':nf.FIN,'6 or 9 bp unit':nf.FIN}; tl=[]
E=E1.set_index('cls')
for y_,(k,l) in zip(ysp,RL): z=E.loc[k]; nf.forest(f,[100*z.share],[100*z.lo],[100*z.hi],[y_],CLC[k]); f.plot([100*z.exp]*2,[y_-.36,y_+.36],color=INK,lw=1.1); tl.append(l)
for y_,(g,v_,l) in zip(ysp[6:],(('in frame',1,'in frame, variable'),('in frame',0,'in frame, stable'),('frame-shifting',1,'shifting, variable'),('frame-shifting',0,'shifting, stable'))):
    z=E2[(E2.grp==g)&(E2['var']==v_)].iloc[0]; c_=nf.FIN if g=='in frame' else nf.ISO; nf.forest(f,[100*z.share],[100*z.lo],[100*z.hi],[y_],c_,fill=[bool(v_)]); f.plot([100*z.exp]*2,[y_-.36,y_+.36],color=INK,lw=1.1); tl.append(l)
f.set_yticks(ysp,tl); f.tick_params(axis='y',length=0); f.set_xlim(0,60); f.set_xticks([0,20,40,60]); f.set_ylim(-.1,11.7); f.set_xlabel('Repeats in flexible regions (%)'); f.plot([],[],color=INK,lw=1.1,label='same proteins, all residues'); f.legend(loc='lower center',bbox_to_anchor=(.45,.99))
# e: structures
SX=[('HELPY','O26006',0,'Type I specificity subunit','$\\it{H. pylori}$'),('NEIG1','Q5F8W9',60,'DNA methyltransferase','$\\it{N. gonorrhoeae}$'),('HAEIN','P44836',0,'TonB-dependent receptor','$\\it{H. influenzae}$'),('NEIG1','Q5F602',0,'Glycosyltransferase','$\\it{N. gonorrhoeae}$'),('PSEAE','Q9I447',120,'Metal transporter','$\\it{P. aeruginosa}$')]
B=ax_(0,151,180,46); B.set_xlim(0,180); B.set_ylim(46,0); B.axis('off'); B.set_zorder(-1); WX=34; x0=7
for i,(k,acc,sp_,t1,t2) in enumerate(SX):
    qq,pl,ca,nb=getp(k,acc); z=RA[(RA.sp==k)&(RA.acc==acc)].sort_values('L').iloc[-1]; em=np.zeros(len(qq),bool); em[z.r0:z.r1+1]=True
    X0=x0+i*WX; nf.picture(fig,[(X0-1)/180,1-184.5/H,(WX-2)/180,20.5/H],INP+f'/struct/five_{acc}.png')
    B.text(X0,8.4,t1,fontsize=5.8,va='center'); B.text(X0,11.7,t2,fontsize=5.8,va='center')
    L_=len(qq); W_=WX-5; B.add_patch(Rectangle((X0,36.0),W_,1.6,fc='#D6D3E3',lw=0)); w_=max((z.r1-z.r0+1)/L_*W_,.7); B.add_patch(Rectangle((X0+z.r0/L_*W_,35.4),w_,2.8,fc=REP,lw=0)); u_=z.unit; B.text(X0,40.8,f'({u_})$_{{{int(z.L//z.k)}}}$, residues {z.r0+1}–{z.r1+1}',fontsize=5.6,va='center')
for l,x,y in (('a',2,5),('b',67,5),('c',2,79),('d',92,79),('e',2,155)): fig.text(x/180,1-y/H,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Figure_5_switches_and_flexible_regions')
