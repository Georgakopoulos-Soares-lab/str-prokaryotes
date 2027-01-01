# Supplementary Figure 28: contractions in P. aeruginosa
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'; DATA=INP+'/clin/figdata.pkl'
import pickle,numpy as np,pandas as pd,sys
sys.path.insert(0,SRC); import natfig as nf; nf.style(); plt=nf.plt; mpl=nf.mpl
F=pickle.load(open(DATA,'rb')); MM=nf.MM; WW,HH=180,188; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY; DOR='#B3364A'
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH])
def gl(ax,q,j,name,lim,tk):
    f=lambda v:np.log10(np.asarray(v,float)+1); rng=np.random.default_rng(3); o=q[q.j!=j]; ax.scatter(f(o.short)+rng.normal(0,.018,len(o)),f(o.long)+rng.normal(0,.018,len(o)),s=3.5,color='#A8A8A8',lw=0,alpha=.55); h=q[q.j==j].iloc[0]; ax.scatter(f(h.short),f(h.long),s=16,color=OR,lw=0,zorder=3)
    ax.plot([-1,4],[-1,4],color=GR,lw=.6,ls=(0,(4,3)),zorder=0); ax.set_xlim(-.12,lim); ax.set_ylim(-.12,lim); ax.set_xticks(f(tk)); ax.set_xticklabels(tk); ax.set_yticks(f(tk)); ax.set_yticklabels(tk); ax.annotate(name,(f(h.short),f(h.long)),xytext=(0,5),textcoords='offset points',fontsize=6,ha='center',color=DOR)
    ax.set_xlabel('Independent losses of a copy'); ax.set_ylabel('Independent gains of a copy',labelpad=1)
# a scan against cystic fibrosis
f=ax_(18,8,68,44); nf.letter(f,'a',dx=-32); Q=F['scan']; Q=Q[Q.change=='shorter']; lp=-np.log10(Q.p.clip(lower=1e-300)); f.scatter(Q.s/1e6,lp,s=4,color='#B5B5B5',lw=0); h=Q.gene.eq('mucA').values&(Q.s==832338).values; f.scatter(Q.s[h]/1e6,lp[h],s=14,color=OR,lw=0,zorder=3); f.annotate('$\\it{mucA}$',(Q.s[h].iloc[0]/1e6,lp[h].iloc[0]),xytext=(5,0),textcoords='offset points',fontsize=6,va='center',color=DOR)
f.axhline(-np.log10(.05/len(Q)),color=GR,lw=.6,ls=(0,(4,3))); f.set_xlim(-.1,6.4); f.set_ylim(0,24); f.set_xlabel('Position in the genome (Mb)'); f.set_ylabel('Association of contraction with\ncystic fibrosis, −log$_{10}$ p')
for g_,p_,dx,ha in (('pirA',1019499,-5,'right'),('mexB',473785,4,'left')):
    h=(Q.s==p_).values; f.scatter(Q.s[h]/1e6,lp[h],s=14,color=OR,lw=0,zorder=3); f.annotate(f'$\\it{{{g_}}}$',(Q.s[h].iloc[0]/1e6,lp[h].iloc[0]),xytext=(dx,3),textcoords='offset points',fontsize=6,va='center',ha=ha,color=DOR,bbox=dict(fc='white',ec='none',pad=.3,alpha=.8))
# b losses against gains
g=ax_(118,8,45,44); nf.letter(g,'b',dx=-28); q=F['gain_pa']; q=q[(q.cls=='GC')&(q.nm==5)&(q.major>.8)]; h_=q[q.j==888].iloc[0]; K_=nf.bubbles(g,q.short,q.long,[(h_.short,h_.long,'$\\it{mucA}$',0,8,'center')],lim=(2.75,2.75),ticks=(0,3,10,30,100,300)); g.legend(handles=K_,title='Tracts',title_fontsize=6,loc='upper left',bbox_to_anchor=(1.0,1.03),handletextpad=.2,alignment='left'); g.set_xlabel('Independent losses of a copy'); g.set_ylabel('Independent gains of a copy',labelpad=1); g.set_title(f'{len(q):,} five-base G/C tracts',fontsize=6.5,loc='center',pad=3)
# c share by number of other changed repeats
Z=pickle.load(open(INP+'/clin/pa_sites.pkl','rb')); B_=Z['burden']; bl=['0–2','3–9','10 or more']
for j,(g_,mx) in enumerate((('mucA',32),('pirA',17),('mexB',10.5))):
    c=ax_(24+j*30,73,26,34); 
    for grp,col,mk,off in (('chronic lung infection',OR,'o',-.14),('other isolates',GR,'s',.14)):
        t_=B_[(B_.gene==g_)&(B_.group==grp)].set_index('other_changed_tracts').loc[bl]; y=np.arange(3)+off; c.hlines(y,100*t_.low.clip(lower=0),100*t_.high,color=col,lw=.8); c.plot(100*t_.share,y,mk,color=col,ms=3.2,label=grp)
    c.set_yticks(range(3)); c.set_yticklabels(bl if j==0 else []); c.set_ylim(2.6,-.6); c.set_xlim(-.03*mx,mx); c.set_title(f'$\\it{{{g_}}}$',fontsize=6.5,loc='center',pad=3)
    if j==0: nf.letter(c,'c',dx=-52); c.set_ylabel('Other changed G/C repeats'); c.legend(loc='lower left',bbox_to_anchor=(-.2,1.12),ncol=2)
    if j==1: c.set_xlabel('Isolates that have lost a copy (%)')
e=ax_(50,134,52,34) if False else ax_(48,132,46,42); nf.letter(e,'e',dx=-130); M=F['mc'].set_index('contrast'); rows=[('all','All relatives','cystic fibrosis'),('same study','Relatives from the same study',''),('at most two other changes','At most two other tracts changed',''),('chronic nonCF vs acute/env','Bronchiectasis or COPD','')]
for i,(k,lab,_) in enumerate(rows):
    r=M.loc[k]; e.plot([100*r.c,100*r.y],[i,i],color='#BBBBBB',lw=1.2,zorder=1); e.plot(100*r.c,i,'o',color=GR,ms=3.6,label='closest relatives with 5 copies' if i==0 else None); e.plot(100*r.y,i,'o',color=OR,ms=3.6,label='isolates with 4 copies' if i==0 else None); e.text(100*max(r.y,r.c)+3,i,f'{int(r.n_or)} origins',fontsize=6,va='center')
e.set_yticks(range(4)); e.set_yticklabels([l for _,l,_ in rows]); e.set_ylim(3.6,-.6); e.set_xlim(0,118); e.set_xticks([0,25,50,75,100]); e.set_xlabel('From cystic fibrosis, or in the last\nrow from bronchiectasis or COPD (%)'); e.legend(loc='lower center',bbox_to_anchor=(.35,1.0),ncol=2)
f=ax_(146,73,30,34); nf.letter(f,'d',dx=-62); R=F['burall'].set_index('grp').loc[['CF','chronic non-CF','acute','environment']]; nm=['Cystic fibrosis','Bronchiectasis\nor COPD','Other infections','Environment']
for i,r in enumerate(R.itertuples()): f.barh(i,100*r.share,height=.6,color=OR if i<2 else GR); f.plot([100*r.low,100*r.high],[i,i],color='#222222',lw=.7); f.text(100*r.high+.6,i,f'{int(r.sum):,}/{int(r.count):,}' if False else f'{int(R["sum"].iloc[i]):,}/{int(R["count"].iloc[i]):,}',fontsize=6,va='center')
f.set_yticks(range(4)); f.set_yticklabels(nm); f.tick_params(axis='y',length=0); f.set_ylim(3.6,-.6); f.set_xlim(0,30); f.set_xlabel('Ten or more G/C repeats\nunlike the closest relative (%)')
g=ax_(134,132,42,42); nf.letter(g,'f',dx=-86); T=F['stu']; T=T[T['count']>=60].sort_values('count',ascending=False).head(12).reset_index(drop=True)
g.barh(range(len(T)),100*T['sum']/T['count'],height=.65,color=OR); g.set_yticks(range(len(T))); g.set_yticklabels([f'{s} ({n})' for s,n in zip(T.st,T['count'])]); g.set_ylim(len(T)-.4,-.6); g.set_xlim(0,100); g.tick_params(axis='y',length=0); g.set_xlabel('Cystic fibrosis isolates with\n4 copies in $\\it{mucA}$ (%)')
finish(fig,'Supplementary_Figure_28_pseudomonas')
