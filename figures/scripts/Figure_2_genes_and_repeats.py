# Figure 2: genes and functions that go with the number of repeats, and with their gain and loss
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
import matplotlib.patheffects as pe

d_=load('genes_and_repeats'); FA,PW,RG,RT,FN,RP=[d_[k] for k in ('families','pathways','repair','rates','functions','repeats')]
HH=186; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FIN,OR,AT,GC=nf.FIN,nf.MAG,nf.ATc,nf.GCc
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
def head(x,y,s): fig.text(x/180,1-y/HH,s,fontsize=7,va='center')
# a: every gene family against the number of arrays
a=ax_(14,10,56,44); m_=FA.fold.between(.36,2.2); a.scatter(FA.fold[m_],FA.z_model.abs()[m_],s=2.2,color='#C5C1D8',lw=0,rasterized=True,zorder=1); r=FA[FA.passes]; a.scatter(r.fold,r.z_model.abs(),s=15,color=[FIN if f>1 else OR for f in r.fold],marker='o',lw=.4,edgecolor='white',zorder=3)
LB={'four helix bundle protein':('TIGR02436',-4,0,'right'),'GxxExxY protein':('GxxExxY',4,0,'left'),'BapA/Bap/LapF family large adhesin':('BapA/LapF adhesin',5,5,'left'),'DUF6364 family protein':('DUF6364',0,6,'center'),'DUF3290 family protein':('DACNV, DUF3290',-6,0,'right'),'DUF6644 family protein':('DUF6644',-3,9,'right')}
for n,(l,dx,dy,ha) in LB.items(): q=FA[FA.family==n].iloc[0]; a.annotate(l,(q.fold,abs(q.z_model)),xytext=(dx,dy),textcoords='offset points',fontsize=6,ha=ha,va='center',arrowprops=dict(arrowstyle='-',lw=.4,color=nf.GREY,shrinkA=0,shrinkB=2) if abs(dy)>4 else None)
nf.logt(a,'x',[.5,.7,1,1.4,2],['0.5','0.7','1','1.4','2']); a.set_xlim(.35,2.3); a.set_ylim(-.6,26); a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_xlabel('STR loci in species with the family\nrelative to species without it'); a.set_ylabel('Effect / standard error')
# b: pathways and gene groups against five measures of repeat number and against length
ROW=[('Gene class','Toxin–antitoxin','Toxin–antitoxin systems'),('Gene class','Transposase or integrase','Transposases, integrases'),('KEGG BRITE','Prokaryotic defense system','Defense systems'),('Broad pathway','DNA restriction and modification','Restriction–modification'),('GO process','DNA integration','DNA integration'),('KEGG BRITE','DNA repair and recombination proteins','DNA repair, recombination'),('GO process','SOS response','SOS response'),('KEGG pathway','Mismatch repair','Mismatch repair'),('KEGG pathway','Homologous recombination','Homologous recombination'),('Broad pathway','Fatty acid and lipid synthesis','Fatty acid and lipid synthesis'),('Broad pathway','Cofactor and vitamin synthesis','Cofactor and vitamin synthesis'),('Broad pathway','Carbohydrate uptake and use','Carbohydrate uptake and use'),('KEGG pathway','Sulfur metabolism','Sulfur metabolism'),('KEGG pathway','Two-component system','Two-component systems')]
COL=[('y_arrays','STR loci'),('y_gc','G/C tracts'),('y_at','A/T tracts'),('y_24','2–4 bp units'),('y_all','All STRs'),('y_long','Long STR loci')]; cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#F4F2F7','#A79FD3','#3B2F63']); nrm=mpl.colors.Normalize(-6,6)
b=ax_(122,20,37,66); W_=PW.set_index(['measure','source','name'])
for i in range(0,len(ROW),2): b.axhspan(i-.5,i+.5,color=nf.ROWB,lw=0,zorder=0)
for i,(s,n,l) in enumerate(ROW):
    for j,(m,_) in enumerate(COL):
        if (m,s,n) not in W_.index: b.text(j+(j==5)*.35,i,'–',ha='center',va='center',fontsize=6,color=nf.GREY); continue
        v=W_.loc[(m,s,n)]; b.scatter(j+(j==5)*.35,i,s=5+48*min(abs(v.zc),6)/6,color=cm(nrm(v.zc)),edgecolor=nf.INK if v.q<.05 else '#BBB7C8',lw=.9 if v.q<.05 else .3,zorder=2)
b.axvline(4.68,color='#BBBBBB',lw=.5); b.set_xlim(-.6,5.95); b.set_ylim(len(ROW)-.5,-.5); b.set_yticks(range(len(ROW)),[r[2] for r in ROW]); b.xaxis.tick_top(); b.set_xticks([0,1,2,3,4,5.35],[c[1] for c in COL],rotation=40,ha='left',rotation_mode='anchor'); b.tick_params(length=0); [s.set_visible(False) for s in b.spines.values()]
cx=ax_(165,30,2,28); cb=fig.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=cx); cb.set_ticks([-6,-3,0,3,6]); cb.outline.set_visible(False); cx.tick_params(length=1.5); fig.text(163/180,1-24.5/HH,'Effect /\nstandard error',fontsize=6,va='center'); fig.legend([Line2D([],[],ls='',marker='o',ms=5,mfc='#A79FD3',mec=nf.INK,mew=.9)],['5% FDR'],loc='upper left',bbox_to_anchor=(161/180,1-63/HH))
# c: genes for repair and exchange
GR=[('Mismatch\nrepair',['mutS','mutL','mutH','nucS']),('Other\nrepair',['dnaE2','imuA','polB','ung','recQ']),('Exchange,\ndefense',['dprA','comEC','type I RM'])]; q=RG.set_index(['y','gene']); FM=lambda g:g if g=='type I RM' else it(g)
for k,(m,x0,w,xl,tk,lab,c) in enumerate((('y_arrays',28,29,(.62,2.3),[.7,1,1.4,2],'STR loci, ratio',FIN),('y_24',61,26,(.935,1.125),[.95,1,1.05,1.1],'2–4 bp units, ratio',nf.GCc))):
    c_=ax_(x0,72,w,51); y=0; ys=[]; ls=[]
    for i,(s,g) in enumerate(GR):
        if i: c_.axhline(y-.8,color='#DDDDDD',lw=.5)
        if k==0: fig.text(4/180,1-(72+50*(y+(len(g)-1)/2+.7)/13.4)/HH,s,fontsize=6,va='center',color='#5F5F5F')
        for g_ in g: v=q.loc[(m,g_)]; nf.forest(c_,[2**v.b],[2**(v.b-1.96*v.s)],[2**(v.b+1.96*v.s)],[y],c,'o',fill=[v.q<.05],ms=3.6); ys.append(y); ls.append(FM(g_)); y+=1
        y+=.6
    c_.set_ylim(y-.2,-.7); c_.set_yticks(ys,ls if k==0 else []); c_.tick_params(axis='y',length=0); nf.logt(c_,'x',tk,[f'{t:g}' for t in tk]); c_.set_xlim(*xl); one(c_); c_.set_xlabel(lab)
head(28,69,'Species with the gene relative to species without it')
# d: losses and gains by number of units
d=ax_(100,97,32,29); 
for ty,c,mk in (('A/T',AT,'o'),('G/C',GC,'s')):
    v=RT[RT.repeat_type==ty]
    for w,ls_,fc in (('losses','-',c),('gains',(0,(3,1.5)),'white')): d.plot(v.units,v[w+'_per_10000'],color=c,lw=.9,ls=ls_,marker=mk,ms=3.4,mfc=fc,mec=c,mew=.7); d.vlines(v.units,v[w+'_low'],v[w+'_high'],color=c,lw=.6,alpha=.7)
nf.logt(d,'y',[.1,1,10,100,1000],['0.1','1','10','100','1,000']); d.set_xticks(range(5,11)); d.set_xlabel('Bases in the tract'); d.set_ylabel('Recent changes per\n10,000 genomes')
d.legend([Line2D([],[],color=AT,marker='o',ms=3.4,lw=.9),Line2D([],[],color=GC,marker='s',ms=3.4,lw=.9),Line2D([],[],color='#555555',lw=.9),Line2D([],[],color='#555555',lw=.9,ls=(0,(3,1.5)))],['A/T','G/C','loss','gain'],loc='upper left',ncol=1,handlelength=1.8)
d2=ax_(146,97,30,29)
for ty,c,mk,dx in (('A/T',AT,'o',-.08),('G/C',GC,'s',.08)): v=RT[RT.repeat_type==ty]; d2.plot(v.units+dx,100*v.share_of_gains,color=c,lw=.9,marker=mk,ms=3.4,mew=0); d2.vlines(v.units+dx,100*v.share_low,100*v.share_high,color=c,lw=.6)
d2.axhline(50,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); d2.set_ylim(0,78); d2.set_yticks([0,25,50,75]); d2.set_xticks(range(5,11)); d2.set_xlabel('Bases in the tract'); d2.set_ylabel('Gains among changes (%)')
# e: functional classes, observed over expected changes
KL=[('Translation','Translation'),('Replication, repair, recombination','Replication, repair'),('RNA synthesis and decay','RNA synthesis, decay'),('Cell wall, division','Cell wall, division'),('Metabolic enzymes','Metabolic enzymes'),('Regulators, signaling','Regulators, signaling'),('Transporters','Transporters'),('Outer membrane, iron uptake','Outer membrane, iron'),('Pili, adhesins, autotransporters','Pili, adhesins'),('Restriction-modification','Restriction–modification'),('Sugar polymers: LPS, capsule','LPS, capsule'),('Hypothetical or uncharacterized','Unknown function')]
e=ax_(34,137,42,39); v=FN[FN.source=='Gene class'].set_index(['repeats','name']); n=len(KL); nf.rowbands(e,n)
for f,c,mk,dy in (('frame shift',FIN,'o',-.17),('in frame',OR,'s',.17)): w=v.loc[f].loc[[k for k,_ in KL]]; nf.forest(e,w.ratio,w.ratio_low,w.ratio_high,np.arange(n)+dy,c,mk,fill=(w.q<.05).values,ms=3.2)
e.set_ylim(n-.4,-.6); e.set_yticks(range(n),[l for _,l in KL]); e.tick_params(axis='y',length=0); nf.logt(e,'x',[.25,.5,1,2,4],['0.25','0.5','1','2','4']); e.set_xlim(.2,4.6); one(e); e.set_xlabel('Recent changes, observed / expected'); e.legend([Line2D([],[],ls='',marker='o',ms=3.4,color=FIN),Line2D([],[],ls='',marker='s',ms=3.4,color=OR)],['shifts the frame','preserves the frame'],loc='lower center',bbox_to_anchor=(.4,1.0),ncol=2)
# f: every repeat in a gene
f=ax_(100,137,54,39); g_=lambda s,n,**k:RP[(RP.species==s)&(RP.gene==n)].sort_values(['losses','gains']).iloc[-1]
HL=[('P_aeruginosa','mucA',0,-7,'center'),('N_gonorrhoeae','mtrC',0,-7,'center'),('P_aeruginosa','mexB',5,5,'left'),('P_aeruginosa','pirA',0,8,'center'),('A_baumannii','adeN',-4,1,'right'),('N_meningitidis','nalP',1,7,'center'),('P_aeruginosa','pscP',-4,2,'right')]
hi=[]
for s,n,dx,dy,ha in HL: v=g_(s,n); hi.append((v.losses,v.gains,it(n),dx,dy,ha))
h=nf.bubbles(f,RP.losses,RP.gains,hi,lim=(2.9,2.75),ticks=(0,3,10,30,100,300),key=(1,10,1000),ref=80000,smax=70); [x.set_path_effects([pe.withStroke(linewidth=1.4,foreground='white')]) for x in f.texts]; f.set_xlabel('Recent losses at one repeat'); f.set_ylabel('Recent gains at one repeat'); f.legend(handles=h,loc='center left',bbox_to_anchor=(1.02,.5),title='repeats',title_fontsize=6,labelspacing=.9)
for l,x,y_ in (('a',2,5),('b',84,5),('c',2,69),('d',84,92),('e',2,132),('f',84,132)): fig.text(x/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Figure_2_genes_and_repeats')
