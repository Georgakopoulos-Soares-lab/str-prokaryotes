# Figure 7: repeats in drug transport genes contract again and again in two infections
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
F=pickle.load(open(INP+'/clin/figdata.pkl','rb')); Z=pickle.load(open(INP+'/clin/pa_sites.pkl','rb')); MM=nf.MM; WW,HH=180,198; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR,TX=nf.FIN,nf.ISO,nf.MAG,'#9A97A6',nf.ACC; ST=INP+'/struct/'
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH]); pic=lambda x,y,w,h,f: nf.picture(fig,[x/WW,1-(y+h)/HH,w/WW,h/HH],ST+f+'.png'); let=lambda s,x,y: fig.text(x/WW,1-y/HH,s,fontsize=8,fontweight='bold',va='center')
# a the four proteins, with the part made before the frameshift, and the repeats
let('a',2,3); a=ax_(0,0,WW,88); a.set_xlim(0,WW); a.set_ylim(88,0); a.axis('off'); T=lambda x,y,s,**k: a.text(x,y,s,**{**dict(fontsize=6.5,va='center'),**k}); BW=35
for j,(sp,g_,role,p,unit,n,full,site,stop,w) in enumerate((('N.\\ gonorrhoeae','mtrC','drug pump, linker subunit','mtrC','GC',6,412,114,145,3.7),('P.\\ aeruginosa','mexB','drug pump, transporter','mexB','C',5,1046,200,202,2.75),('P.\\ aeruginosa','pirA','siderophore receptor','pirA','C',5,742,425,468,2.75),('P.\\ aeruginosa','mucA','alginate regulator','mucA','G',5,194,143,146,2.75))):
    x=7+j*43.5; T(x,3,f'$\\it{{{sp}}}$ $\\it{{{g_}}}$'); T(x,6.6,role,fontsize=6,color='#555555'); pic(x,9.5,BW,41,p); sc=BW/full
    for y,k in ((54.5,n),(66,n-1)):
        o=k==n; nf.tiles(a,x,y,w,3.8,[unit]*k,FIN if o else OR,fs=4.7); T(x+n*w+1.2,y+2,f'{k} copies',fontsize=5.8,color='#222222' if o else TX); nf.protein(a,x,y+4.7,3.4,sc,full,None if o else site,None if o else stop,f'{full:,} residues' if o else None)
    T(x,76.6,f'stop after {stop} residues',fontsize=5.8,color=TX)
for i,(c_,l) in enumerate(((ISO,'unchanged'),(nf.REPB,'encoded by the repeat'),('#EE9CA1','changed or lost after the contraction'))): xx=(47,66,96)[i]; a.add_patch(mpl.patches.Rectangle((xx,81.3),2.2,2.2,fc=c_,ec='none')); T(xx+3.2,82.5,l,fontsize=5.8)
# b MIC against closest relatives
Y2=98; let('b',2,Y2-6); b=ax_(17,Y2,36,36); P=F['pairs']; lim=(-9.4,5); b.fill_between(lim,lim,[-9.4,-9.4],color=nf.ROWB,lw=0,zorder=-1); b.plot(lim,lim,color='#9A9A9A',lw=.6,ls=(0,(4,3)),zorder=0); b.scatter(P.rel,P.own,s=11,color=OR,lw=.3,edgecolor='white',alpha=.75); b.set_xlim(lim); b.set_ylim(lim); tk=[-8,-5,-2,1,4]; tl=['0.004','0.03','0.25','2','16']
b.set_xticks(tk); b.set_xticklabels(tl); b.set_yticks(tk); b.set_yticklabels(tl); b.set_xlabel('Azithromycin MIC of closest\nrelatives (mg l$^{-1}$)'); b.set_ylabel('MIC with 5 copies (mg l$^{-1}$)'); b.text(2.0,3.5,'equal',fontsize=6,color='#555555',ha='right',va='center'); b.text(4.6,-8.6,'lower with 5 copies',fontsize=6,color='#555555',ha='right',va='center')
# c site of infection
let('c',62,Y2-6); c=ax_(78,Y2,40,36); S=F['site']; sites=['cervix','urethra','rectum','pharynx']; nf.rowbands(c,4)
for k,lab,col,mk,off,ms in (('Global','Global',FIN,'o',-.24,4.4),('Australia','Australian',ISO,'s',0,4),('New','Other public',OR,'^',.24,4.6)):
    s=S[S.set_==k].set_index('site').loc[sites]; N=int(s['count'].sum()); y=np.arange(4)+off; c.hlines(y,100*s.low,100*s.high,color=col,lw=1.1); c.plot(100*s.share,y,mk,color=col,ms=ms,mec='white',mew=.4,label=f'{lab} ({N:,})')
c.set_yticks(range(4)); c.set_yticklabels([x.capitalize() for x in sites]); c.tick_params(axis='y',length=0); c.set_ylim(3.5,-.5); c.set_xlim(0,19.5); c.set_xticks([0,5,10,15]); c.set_xlabel('Isolates with 5 copies in $\\it{mtrC}$ (%)'); c.legend(loc='lower left',bbox_to_anchor=(-.36,1.0),ncol=3,handlelength=.8,columnspacing=.8,handletextpad=.3)
# d independent losses and gains at every dinucleotide repeat; e every five-base G/C repeat in genes, chronic lung infection against other isolates
let('d',124,Y2-6); q=F['gain_ng']; q=q[q.k==2]; d=ax_(140,Y2,36,36); h=q[q.j==11624].iloc[0]; o=q[q.j!=11624]; k=nf.bubbles(d,o.short,o.long,[(h.short,h.long,'$\\it{mtrC}$',0,8,'center')],(2.5,2.5),smax=60); d.set_title(f'{len(q)} dinucleotide repeats',fontsize=6.5,loc='center',pad=4); d.set_xlabel('Independent losses of a copy'); d.set_ylabel('Independent gains of a copy',labelpad=1)
d.legend(handles=k[:3],loc='upper left',bbox_to_anchor=(.0,1.02),title='number of\nrepeats',title_fontsize=5.6,fontsize=5.6,labelspacing=.45,handletextpad=.3,alignment='left')
Y3=152; let('e',2,Y3-6); q=Z['sites']; e=ax_(17,Y3,36,36); top=q.sort_values('loss_chronic',ascending=False).iloc[:3]; o=q.drop(top.index); k=nf.bubbles(e,o.loss_other,o.loss_chronic,[(r.loss_other,r.loss_chronic,f'$\\it{{{r.gene}}}$',7,5 if r.gene=='pirA' else 0,'left') for r in top.itertuples()],(2.55,2.55),smax=44)
e.set_xlabel('Independent losses of a base,\nother isolates'); e.set_ylabel('Independent losses of a base,\nchronic lung infection',labelpad=1); e.set_title(f'{len(q):,} five-base G/C repeats in genes',fontsize=6.5,loc='center',pad=4); e.legend(handles=k,loc='lower left',bbox_to_anchor=(1.0,.0),title='number of\nrepeats',title_fontsize=5.6,fontsize=5.6,labelspacing=.55,handletextpad=.3,alignment='left',borderaxespad=0)
# f share of isolates by source
let('f',74,Y3-6); T_=Z['source']; so=['cystic fibrosis','bronchiectasis or COPD','other infections','environment']; ln=['Cystic fibrosis','Bronchiectasis\nor COPD','Other infections','Environment']
for j,(g_,mx,tk) in enumerate((('mucA',24,[0,10,20]),('pirA',6.4,[0,2,4,6]),('mexB',5.4,[0,2,4]))):
    b=ax_(98+j*27.5,Y3,23,36); t=T_[T_.gene==g_].set_index('source').loc[so]; nf.rowbands(b,4)
    for i,r in enumerate(t.itertuples()):
        col=OR if i<2 else GR; b.barh(i,100*r.share,height=.36,color=col,alpha=1); b.plot([100*max(r.low,0),100*r.high],[i,i],color='#222222',lw=.8); b.text(mx,i-.33,f'{r.k:,}/{r.n:,}',fontsize=5.6,va='center',ha='right',color='#5F5C6B')
    b.set_yticks(range(4)); b.set_yticklabels(ln if j==0 else []); b.tick_params(axis='y',length=0); b.set_ylim(3.5,-.5); b.set_xlim(0,mx); b.set_xticks(tk); b.set_title(f'$\\it{{{g_}}}$',fontsize=6.5,loc='center',pad=4)
fig.text((98+39)/WW,1-(Y3+42.5)/HH,'Isolates that have lost a base (%)',fontsize=7,ha='center',va='center')
finish(fig,'Figure_7_contractions_in_infection')
