# Supplementary Figure 27: controls for the contraction in mtrC
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'; DATA=INP+'/clin/figdata.pkl'
import pickle,numpy as np,pandas as pd,sys
sys.path.insert(0,SRC); import natfig as nf; nf.style(); plt=nf.plt; mpl=nf.mpl
F=pickle.load(open(DATA,'rb')); MM=nf.MM; WW,HH=180,122; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY; DOR='#B3364A'
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH])
a=ax_(24,8,42,40); nf.letter(a,'a',dx=-48); L=F['fs']; dr=['Azithromycin','Ceftriaxone','Ciprofloxacin']
for g,col,mk,off,lab in (('mtrC 5 copies',OR,'o',-.16,'$\\it{mtrC}$, 5 copies'),('farA 7 copies',FIN,'s',.16,'$\\it{farA}$, 7 copies')):
    t=L[L.group==g].set_index('drug').loc[dr]; nf.forest(a,t.fold,t.low,t.high,np.arange(3)+off,col,m=mk,ms=3.2); a.plot([],[],mk,color=col,ms=3.2,label=lab)
a.axvline(1,color=GR,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(a,'x',[.125,.25,.5,1],['0.125','0.25','0.5','1']); a.set_xlim(.08,1.4); a.set_yticks(range(3)); a.set_yticklabels(dr); a.set_ylim(2.6,-.6); a.set_xlabel('MIC relative to closest relatives'); a.legend(loc='lower center',bbox_to_anchor=(.42,1.0),ncol=2)
b=ax_(84,8,34,40); nf.letter(b,'b',dx=-34); S=F['sitf']; sites=['cervix','urethra','rectum','pharynx']
for k,lab,col,mk,off in (('Global','Global',FIN,'o',-.22),('Australia','Australian',ISO,'s',0),('New','Other public',OR,'^',.22)):
    s=S[S.set_==k].set_index('site').loc[sites]; y=np.arange(4)+off; b.hlines(y,100*s.low,100*s.high,color=col,lw=.8); b.plot(100*s.share,y,mk,color=col,ms=3.2,label=f'{lab} ({int(s["count"].sum()):,})')
b.set_yticks(range(4)); b.set_yticklabels([x.capitalize() for x in sites]); b.set_ylim(3.6,-.5); b.set_xlim(0,38); b.set_xlabel('Isolates with 7 or 9 copies\nin $\\it{farA}$ (%)'); b.legend(loc='lower right',bbox_to_anchor=(1.08,.0),handlelength=1)
c=ax_(143,8,33,40); nf.letter(c,'c',dx=-52); ks=[('Global','Global'),('Australia','Australian'),('New','Other public'),('All','Combined'),('New without one Canadian collection','Other public*'),('All without one Canadian collection','Combined*')]
for nm,col,mk,off,lab in (('sor',OR,'o',-.17,'$\\it{mtrC}$'),('sof',FIN,'s',.17,'$\\it{farA}$')):
    t=F[nm].set_index('set').loc[[k for k,_ in ks]]; nf.forest(c,t.OR,t.low,t.high,np.arange(6)+off,col,m=mk,ms=3); c.plot([],[],mk,color=col,ms=3,label=lab)
c.axvline(1,color=GR,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(c,'x',[.5,1,2,4,8]); c.set_xlim(.38,9); c.set_yticks(range(6)); c.set_yticklabels([l for _,l in ks]); c.set_ylim(5.6,-.6); c.set_xlabel('Odds ratio, cervix against\nother sites'); c.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2)
d=ax_(24,70,152,40); nf.letter(d,'d',dx=-30); Q=F['ngscan'].dropna(subset=['p']); lp=-np.log10(Q.p); up=(Q['diff']>0).values; d.scatter(Q.s/1e6,lp,s=5,color='#B5B5B5',lw=0); h=(Q.gene=='mtrC').values; d.scatter(Q.s[h]/1e6,lp[h],s=14,color=OR,lw=0,zorder=3); d.annotate('$\\it{mtrC}$',(Q.s[h].iloc[0]/1e6,lp[h].iloc[0]),xytext=(0,-9),textcoords='offset points',fontsize=6,ha='center',color=DOR,bbox=dict(fc='white',ec='none',pad=.4,alpha=.85))
d.axhline(-np.log10(.05/len(Q)),color=GR,lw=.6,ls=(0,(4,3))); d.set_ylim(0,4.6); d.set_xlabel('Position in the genome (Mb)'); d.set_ylabel('Association with cervical\ninfection, −log$_{10}$ p')
finish(fig,'Supplementary_Figure_27_gonorrhoea')
