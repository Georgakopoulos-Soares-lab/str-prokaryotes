# Supplementary Figure 2: species in the panel and calibration of drafts
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_1_calibration'))
# Supplementary Figure 2: species in the panel and calibration of draft genomes
nf.style(); LSH={'Finished':('Complete genomes',nf.FIN,'o'),'Isolate draft':('Draft genomes',nf.ISO,'s'),'MAG':('Metagenome-assembled',nf.MAG,'^')}
fig=plt.figure(figsize=(nf.W,178*nf.MM)); HH=178
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
one=lambda ax,ls='x': (ax.axvline if ls=='x' else ax.axhline)(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0)
T=D['Fig1b'].set_index('phylum'); od=list(T.index); y=np.arange(len(od))[::-1]; a=ax_(32,12,54,92); [a.axhspan(i-.5,i+.5,color=nf.ROWB,lw=0,zorder=-1) for i in range(1,len(od),2)]
for j,l in enumerate(('Finished','Isolate draft','MAG')): a.plot(T[l].where(T[l]>0),y+.25*(1-j),LSH[l][2],ms=3.2,color=LSH[l][1],mew=0,label=LSH[l][0])
nf.logt(a,'x',[10,100,1000,10000],['10','100','1,000','10,000']); a.set_xlim(5,50000); a.set_yticks(y,od); a.tick_params(axis='y',length=0); a.set_ylim(-.6,len(od)-.4); a.set_xlabel('Species'); a.legend(loc='lower left',bbox_to_anchor=(-.42,1.0),ncols=3)
CT=D['Fig1c']; cl=list(CT[CT.type=='Isolate draft'].cls); y=np.arange(len(cl))[::-1]; b=ax_(124,12,52,36)
for t,dy in (('Isolate draft',.15),('MAG',-.15)): x=CT[CT.type==t].set_index('cls').loc[cl]; nf.forest(b,x.ratio,x.lo,x.hi,y+dy,LSH[t][1],LSH[t][2],label=LSH[t][0])
one(b); b.axvspan(.9,1.1,color='#EFEFEF',lw=0,zorder=-1); nf.logt(b,'x',[.9,1,1.2,1.5]); b.set_yticks(y,[k.replace('Arrays','STR loci') for k in cl]); b.tick_params(axis='y',length=0); b.set_ylim(-.6,len(cl)-.4); b.set_xlabel('Density in drafts / complete genomes'); b.legend(loc='lower left',bbox_to_anchor=(-.1,1.0),ncols=2)
q=D['Fig1d']; q=q[(q.fin>0)&(q.dr>0)]; c=ax_(124,65,52,39); c.plot([.004,300],[.004,300],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.scatter(q.fin,q.dr,s=4,color=nf.ISO,alpha=.5,lw=0,rasterized=True); nf.logt(c,'x',[.1,1,10,100]); nf.logt(c,'y',[.1,1,10,100]); lim=(min(q.fin.min(),q.dr.min())*.8,max(q.fin.max(),q.dr.max())*1.25); c.set_xlim(lim); c.set_ylim(lim); c.set_xlabel('STR loci per Mb, complete genomes'); c.set_ylabel('STR loci per Mb,\nisolate drafts'); rr=np.corrcoef(np.log(q.fin),np.log(q.dr))[0,1]; c.text(.05,.97,f'r = {rr:.2f}\nn = {len(q):,} species',transform=c.transAxes,va='top',fontsize=6)
CFr=D['SFig1a']; d=ax_(15,124,42,40)
for t in ('Isolate draft','MAG'): x=CFr[CFr.type==t]; d.errorbar(x.fr,x.ratio,yerr=[x.ratio-x.lo,x.hi-x.ratio],fmt=LSH[t][2]+'-',ms=3.2,lw=.7,elinewidth=.7,color=LSH[t][1],label=LSH[t][0])
fx=np.logspace(-.2,2.35,60); d.plot(fx,np.exp(bfac[0]+bfac[1]*np.maximum(np.log2(fx/20),0)),color=nf.INK,lw=.7,ls=':',label='correction, isolates'); one(d,'y'); nf.logt(d,'x',[1,3,10,30,100]); d.set_ylim(.55,1.62); d.set_xlabel('Contigs per Mb'); d.set_ylabel('STR loci in\ndrafts / complete genomes'); d.legend(loc='upper left')
j=D['SFig1b']; e=ax_(76,124,40,40); e.scatter(j.Ssim,j.Nexp,s=3,color='#5E5E5E',alpha=.4,lw=0,rasterized=True); e.plot([30,1e4],[30,1e4],color=nf.ACC,lw=.7,ls=(0,(4,3))); nf.logt(e,'x',[100,1000,10000],['100','1,000','10,000']); nf.logt(e,'y',[100,1000,10000],['100','1,000','10,000']); e.set_xlabel('Expected STRs, simulated sequence'); e.set_ylabel('Expected STRs, closed form'); e.text(.05,.96,f'median ratio {(j.Ssim/j.Nexp).median():.3f}\nn = {len(j):,} genomes',transform=e.transAxes,va='top',fontsize=6)
f=ax_(134,124,42,40); P_=D['SFig1c']
for l,cc,m in (('G/C tracts, ≥8 bp',nf.GCc,'s'),('A/T tracts, ≥9 bp',nf.ATc,'o'),('STR arrays',nf.INK,'D')): x=P_[P_.cls==l]; f.errorbar(range(len(x)),x.ratio,yerr=[x.ratio-x.lo,x.hi-x.ratio],fmt=m+'-',ms=3.2,lw=.7,elinewidth=.7,color=cc,label=l.replace('STR arrays','STR loci'))
one(f,'y'); f.set_xticks(range(5),P_.period.unique(),rotation=35,ha='right',rotation_mode='anchor'); f.set_xlabel('Release of the draft'); f.set_ylabel('Median density,\ndrafts / complete genomes'); f.legend(loc='upper left'); f.set_ylim(.8,2.05)
for l,x,y in (('a',2,7),('b',94,7),('c',94,60),('d',2,119),('e',62,119),('f',120,119)): fig.text(x/180,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_2_calibration')
