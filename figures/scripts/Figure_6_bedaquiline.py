# Figure 6: bedaquiline resistance
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'; DATA=INP+'/amr/figdata.pkl'
# main figure: a six-base repeat in Rv0678 and bedaquiline resistance (reads figdata.pkl made by analysis/31)
import pickle,numpy as np,pandas as pd,sys
sys.path.insert(0,SRC); import natfig as nf; nf.style(); plt=nf.plt; mpl=nf.mpl
F=pickle.load(open(DATA,'rb')); MM=nf.MM; WW,HH=180,166; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY; LGR='#CFCFCF'
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH])
# a schematic
a=ax_(4,7,98,38); a.set_xlim(0,98); a.set_ylim(38,0); a.axis('off')
sc=56/165; x0=39
for y,lab,seq,n,L in ((8,'6 copies','GGGGGG',6,165),(19,'7 copies','GGGGGGG',7,80),(30,'5 copies','GGGGG',5,73)):
    a.text(1,y+1.2,lab,fontsize=6.5,va='center',fontweight='bold' if n==6 else 'normal')
    nf.tiles(a,14,y-1,2.75,4.4,'G'*n,FIN if n==6 else OR,fs=5.2)
    if n==6: nf.protein(a,x0,y-1,4.4,sc,165,label='Rv0678, 165 residues',fs=6)
    else: nf.protein(a,x0,y-1,4.4,sc,165,66,L); a.text(x0+L*sc+1.2,y+1.25,f'stop after {L}',fontsize=6,va='center',color=nf.ACC)
    if n==6: a.plot([x0+64.5*sc]*2,[y+3.6,y+5.6],color=GR,lw=.6); a.text(x0+64.5*sc,y+7.3,'codons 65 and 66',fontsize=5.5,ha='center',va='center',color='#555555')
# b structure
b=ax_(112,4,66,41); b.axis('off'); nf.picture(fig,[120/WW,1-45/HH,57/WW,41/HH],INP+'/struct/rv0678.png')
for k,(q,t_) in enumerate(((nf.ISO,'unchanged'),(nf.REPB,'encoded by the repeat'),('#EE9CA1','altered or lost'))): fig.text(105.5/WW+.012,1-(38.5+k*3.4)/HH,t_,fontsize=6,va='center'); fig.patches.append(mpl.patches.Rectangle((105/WW,1-(39.3+k*3.4)/HH),1.8/WW,1.6/HH,transform=fig.transFigure,fc=q,ec='none'))
# c scan
c=ax_(14,56,82,42); R=F['RS']; R=R[R.change=='any'].copy(); R['lp']=-np.log10(R.p)
c.scatter(R.pos/1e6,R.lp,s=4,color=LGR,lw=0,rasterized=False); hi=R[R.p<F['thr']]
q=R[(R.gene=='Rv0678')&(R.pos==779181)]; c.scatter(q.pos/1e6,q.lp,s=9,color=OR,lw=0,zorder=3); q=R[(R.gene=='glpK')&(R.pos==4139183)]; c.scatter(q.pos/1e6,q.lp,s=9,color=ISO,lw=0,zorder=3)
c.axhline(-np.log10(F['thr']),color=GR,lw=.6,ls=(0,(4,3))); 
best=R.loc[R[R.gene=='Rv0678'].lp.idxmax()]; c.annotate('$\\it{Rv0678}$, bedaquiline',(best.pos/1e6,best.lp),xytext=(5,0),textcoords='offset points',fontsize=6,va='center',color='#B3364A')
g=R[(R.gene=='glpK')&(R.pos==4139183)].sort_values('lp').iloc[::-1]; c.annotate('$\\it{glpK}$, ethambutol',(g.pos.iloc[0]/1e6,g.lp.iloc[0]),xytext=(-5,3),textcoords='offset points',fontsize=6,va='center',ha='right',color='#6A5FB0')
c.set_xlabel('Position in the genome (Mb)'); c.set_ylabel('Association with drug\nconcentration, −log$_{10}$ p'); c.set_xlim(-.05,4.46); c.set_ylim(0,15)
# d distribution
d=ax_(130,56,46,42); T_=F['DT']; gs=list(dict.fromkeys(T_.group)); lev=sorted(T_.mic.unique())
nmz={'No change':'No change','7 copies':'7 copies','5 copies':'5 copies','Other frameshift':'Other frameshift','7 copies, pump lost':'7 copies, pump lost','Pump lost only':'Pump lost only'}
for i,gq in enumerate(gs):
    t=T_[T_.group==gq]; n=t.isolates.iloc[0]; col=OR if gq in('7 copies','5 copies') else (FIN if gq=='Other frameshift' else GR if 'lost' not in gq else ISO)
    d.scatter([lev.index(m) for m in t.mic],[i]*len(t),s=t['count']/n*110,color=col,lw=0); d.text(-1.0,i,f'{nmz[gq]} ({n:,})',ha='right',va='center',fontsize=6)
d.set_yticks([]); d.set_ylim(len(gs)-.4,-.6); d.set_xlim(-.6,len(lev)-.4); d.set_xticks(range(len(lev))); d.set_xticklabels([('≤' if k==0 else '')+f'{m:g}' if k%2==0 else '' for k,m in enumerate(lev)]); d.spines['left'].set_visible(False); d.set_xlabel('Bedaquiline MIC (mg l$^{-1}$)'); d.axvline(4.5,color=GR,lw=.6,ls=(0,(4,3))); d.text(4.7,-.75,'resistant',fontsize=6,color='#555555',va='center'); d.legend(handles=[Line2D([],[],ls='',marker='o',ms=(k*110/100)**.5,mfc=LGR,mec='none',label=f'{k}%') for k in (5,25,75)],loc='upper right',bbox_to_anchor=(-.07,-.03),ncol=3,handletextpad=.2,columnspacing=.7,title='share of the group',title_fontsize=6,labelspacing=.9)
# e drugs
e=ax_(32,112,64,46); L=F['LM']; full=dict(AMI='Amikacin',BDQ='Bedaquiline',CFZ='Clofazimine',DLM='Delamanid',EMB='Ethambutol',ETH='Ethionamide',INH='Isoniazid',KAN='Kanamycin',LEV='Levofloxacin',LZD='Linezolid',MXF='Moxifloxacin',RIF='Rifampicin',RFB='Rifabutin'); ds=['BDQ','CFZ']+sorted(set(full)-{'BDQ','CFZ'},key=lambda k:full[k])
for gq,col,mk,off,lab in (('Rv0678 repeat, pump intact',OR,'o',-.2,'repeat length changed'),('Rv0678 other frameshift, pump intact',FIN,'s',.2,'other frameshift')):
    t=L[L.group==gq].set_index('drug').loc[ds]; nf.forest(e,t.fold,t.low,t.high,np.arange(len(ds))+off,col,m=mk,fill=(t.p<.05/26).values,ms=3)
    e.plot([],[],mk,color=col,ms=3,label=lab)
e.axvline(1,color=GR,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(e,'x',[.5,1,2,4]); e.set_xlim(.4,5.2); e.set_yticks(range(len(ds))); e.set_yticklabels([full[k] for k in ds]); e.set_ylim(len(ds)-.4,-.6); e.set_xlabel('MIC relative to isolates without the change'); e.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2)
# f independent isolates
f=ax_(130,112,46,46); W_=F['RW']; gg=[('no variant, pump intact','No change'),('repeat, pump intact','Repeat changed'),('other frameshift, pump intact','Other frameshift')]; y=0; yt=[];yl=[]
for dr in ('Bedaquiline','Clofazimine'):
    f.text(-.72*1,y-.75,dr,fontsize=6.5,fontweight='bold',va='center',transform=mpl.transforms.blended_transform_factory(f.transAxes,f.transData),ha='left')
    for k,lab in gg:
        r=W_[(W_.drug==dr)&(W_.group==k)].iloc[0]; col={'No change':GR,'Repeat changed':OR,'Other frameshift':FIN}[lab]; f.barh(y,100*r.share,height=.62,color=col); f.plot([100*r.low,100*r.high],[y,y],color='#222222',lw=.7); yt.append(y); yl.append(f'{lab} ({int(r.n):,})'); y+=1
    y+=1.1
f.set_yticks(yt); f.set_yticklabels(yl); f.tick_params(axis='y',length=0); f.set_ylim(y-1.5,-1.2); f.set_xlim(0,100); f.set_xlabel('Resistant isolates (%)')
for l,x,y in (('a',2,5),('b',102,5),('c',2,51),('d',99,51),('e',2,108),('f',99,108)): fig.text(x/WW,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Figure_6_bedaquiline')
