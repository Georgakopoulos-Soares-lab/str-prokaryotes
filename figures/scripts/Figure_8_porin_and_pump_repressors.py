# Figure 8: a six-base duplication in a porin and frameshifts in two pump repressors
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
H=pickle.load(open(INP+'/clin/health.pkl','rb')); MM=nf.MM; WW,HH=180,210; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR,TX=nf.FIN,nf.ISO,nf.MAG,'#9A97A6',nf.ACC; ST=INP+'/struct/'
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH]); pic=lambda x,y,w,h,f,crop=None: nf.picture(fig,[x/WW,1-(y+h)/HH,w/WW,h/HH],ST+f+'.png',crop)
let=lambda s,x,y: fig.text(x/WW,1-y/HH,s,fontsize=8,fontweight='bold',va='center')
# a what changes in the three genes: porin seen from outside the cell, pore cut open above loop 3, and the repeats
let('a',2,3); a=ax_(0,0,WW,96); a.set_xlim(0,WW); a.set_ylim(96,0); a.axis('off'); T=lambda x,y,s,**k: a.text(x,y,s,**{**dict(fontsize=6.5,va='center'),**k})
T(6,3,'$\\it{K.\\ pneumoniae}$ porin OmpK36'); pic(5,8,46,44,'ompK36_trimer'); T(28,55,'Three pores, from outside the cell',ha='center',fontsize=6,color='#555555')
C=(470,430,1130,1090)
for x0,f,lab,cod,aa,new in ((58,'pore_wt','One copy',['GAA','TTC','GGC','GGC','GAC','ACC','TAC'],'EFGGDTY',()),(121,'pore_gd','Two copies',['GAA','TTC','GGC','GGC','GAC','GGC','GAC','ACC','TAC'],'EFGGDGDTY',(5,6))):
    cx=x0+27; T(cx,5,lab,ha='center',fontweight='bold'); q=pic(cx-19,8.5,38,38,f,C); q.add_patch(mpl.patches.Circle((330,330),326,fc='none',ec='#B9B4D0',lw=.8,transform=q.transData)); q.images[0].set_clip_path(mpl.patches.Circle((330,330),326,transform=q.transData))
    w=5.6; x=cx-len(cod)*w/2; nf.tiles(a,x,49.5,w,4.2,cod,[OR if i in new else FIN if i in (3,4) else '#DEDCE6' for i in range(len(cod))],fs=5,tc=['white' if i in new or i in (3,4) else '#333333' for i in range(len(cod))])
    for i,p in enumerate(aa): T(x+i*w+w/2,56,p,ha='center',fontsize=6.5,color=TX if i in new else '#222222',fontweight='bold' if i in new else 'normal')
a.annotate('',xy=(117.5,27.5),xytext=(108.5,27.5),arrowprops=dict(arrowstyle='-|>,head_width=.18,head_length=.35',color='#777777',lw=.8)); T(113,24,'+ GGCGAC',ha='center',fontsize=5.6,color=TX)
a.plot([4,176],[60.5,60.5],color='#E3E1EA',lw=.6)
T(6,64.5,'$\\it{K.\\ pneumoniae}$ pump repressor AcrR'); pic(5,67.5,44,27,'acrR')
def rows(x,y0,unit,vers,full,name,sc):
    for r,(k,site,stop) in enumerate(vers):
        y=y0+8.2*r; n=stop is None; nf.tiles(a,x,y,2.75,3.6,[unit]*k,FIN if n else OR,fs=4.9); T(x+7*2.75+1,y+1.9,f'{k} bases',fontsize=5.8,color='#222222' if n else TX); nf.protein(a,x+31,y,3.6,sc,full,site,stop,f'{name}, {full} residues' if n else None)
        if not n: T(x+31+stop*sc+1.2,y+1.9,f'stop after {stop}',fontsize=5.6,color=TX)
rows(52,69.5,'G',[(6,None,None),(5,46,92),(7,46,54)],216,'AcrR',31/216)
T(121,64.5,'$\\it{A.\\ baumannii}$ pump repressor AdeN'); rows(121,69.5,'T',[(6,None,None),(7,83,83)],217,'AdeN',26/217)
for i,(c_,l) in enumerate(((ISO,'unchanged'),(nf.REPB,'encoded by the repeat'),('#EE9CA1','changed or lost'))): xx=(52,70,99)[i]; a.add_patch(mpl.patches.Rectangle((xx,93),2.2,2.2,fc=c_,ec='none')); T(xx+3.2,94.2,l,fontsize=5.8)
# b share resistant to meropenem by enzyme and state of the second porin; values from analysis/43_ompk35_and_resistance.py
Y2,HB=106,46; let('b',2,Y2-7); DG='#5F5C6B'; b=ax_(35,Y2,27.3,HB); B=pd.read_csv(INP+'/clin/Fig8b_ompK35.csv'); tb,tc=b.get_yaxis_transform(),None; FS=dict(fontsize=5.8,va='center')
for g,l in enumerate(B.Carbapenemase.unique()):
    if g%2==0: b.axhspan(2*g-.5,2*g+1.5,color=nf.ROWB,lw=0,zorder=-2)
    b.text(-1.03,2*g+.5,l,transform=tb,**FS)
    for j,k in enumerate(('intact','lost')):
        b.text(-.04,2*g+j,k,transform=tb,ha='right',**FS)
        for u,col,mk,off,x in (('duplication',OR,'o',-.18,1.06),('no duplication',GR,'s',.18,1.38)):
            r=B[(B.Carbapenemase==l)&(B.OmpK35==k)&(B.ompK36==u)].iloc[0]; y=2*g+j+off; b.hlines(y,r.Lower_95,r.Upper_95,color=col,lw=1.1,zorder=2); b.plot(r.Percent,y,mk,color=col,ms=4.4 if mk=='o' else 3.8,mec='white',mew=.4,label=u if g+j==0 else None,zorder=3,clip_on=False); b.text(x,2*g+j,f'{r.Resistant}/{r.Tested}',transform=tb,fontsize=5.6,va='center',color=TX if mk=='o' else DG)
b.set_ylim(9.5,-.5); b.set_yticks([]); b.set_xlim(-3,103); b.set_xticks([0,50,100]); b.set_xlabel('Isolates resistant to\nmeropenem (%)'); b.text(-1.03,-.95,'Carbapenemase',transform=tb,fontsize=5.6,va='center',color=DG); b.text(-.04,-.95,'OmpK35',transform=tb,ha='right',fontsize=5.6,va='center',color=DG); b.legend(loc='lower left',bbox_to_anchor=(-.1,1.04),ncol=2)
# c odds ratios by drug, within the same enzyme and within the same enzyme and state of OmpK35
let('c',86,Y2-7); c=ax_(113.5,Y2,31.3,HB); Q=pd.read_csv(INP+'/clin/Fig8c_ompK35.csv'); N_=list(Q.Drug.unique()); nf.rowbands(c,len(N_)); nf.logt(c,'x',[1,10,100]); one(c); fm=lambda v:f'{v:.0f}' if v>=9.5 else f'{v:.1f}'
for i,n in enumerate(N_):
    for w,col,mk,off,lab in (('carbapenemase type',GR,'s',-.2,'carbapenemase'),('carbapenemase type and OmpK35',OR,'o',.2,'carbapenemase and OmpK35')):
        r=Q[(Q.Drug==n)&(Q.Compared_within_the_same==w)].iloc[0]; f_=r.Lower_95>1 or r.Upper_95<1; c.plot([r.Lower_95,r.Upper_95],[i+off]*2,color=col,lw=1.1,zorder=2); c.plot(r.Odds_ratio,i+off,mk,ms=4.4 if mk=='o' else 3.8,color=col,mfc=col if f_ else 'white',mec='white' if f_ else col,mew=.4 if f_ else .8,zorder=3,label=lab if i==0 else None); c.text(1.06,i+off,f'{fm(r.Odds_ratio)} ({fm(r.Lower_95)}–{fm(r.Upper_95)})',transform=c.get_yaxis_transform(),fontsize=5.6,va='center',color=TX if mk=='o' else DG)
c.set_yticks(range(len(N_))); c.set_yticklabels([n.replace('–','–\n') for n in N_]); c.set_ylim(len(N_)-.5,-.5); c.set_xlim(.4,300); c.set_xlabel('Odds ratio for resistance\nwith the duplication'); c.tick_params(axis='y',length=0); c.text(1.06,-.65,'odds ratio (95% interval)',transform=c.get_yaxis_transform(),fontsize=5.6,va='center',color=DG); c.legend(loc='lower left',bbox_to_anchor=(-.02,1.04),ncol=2); fig.text(92/WW,1-(Y2-4.6)/HH,'within the same',fontsize=5.8,va='center',color=DG)
# d,e losses and gains at every repeat of the same kind
Y3=173
def gl(x,q,tag,name,lim,tk,title,s,dx,dy,ha):
    let(s,x-15,Y3-6); ax=ax_(x,Y3,31,29); h=q[(q.tag==tag)].sort_values('tot').iloc[-1]; o=q.drop(h.name); k=nf.bubbles(ax,o.loss,o.gain,[(h.loss,h.gain,name,dx,dy,ha)],(lim,lim),tk); ax.set_title(title,fontsize=6.5,loc='center',pad=4); ax.set_xlabel('Independent losses of a base'); ax.set_ylabel('Independent gains of a base',labelpad=1); return ax,k
d,_=gl(17,H['ab'],'ACICU_RS10555','$\\it{adeN}$',2.05,[0,1,3,10,30,100],f"{len(H['ab']):,} six-base A/T repeats",'d',-5,5,'right')
e,k=gl(66,H['kp'],'KPHS_11900','$\\it{acrR}$',1.62,[0,1,3,10,30],f"{len(H['kp']):,} six-base G/C repeats",'e',0,7,'center')
e.legend(handles=k,loc='upper left',bbox_to_anchor=(1.0,1.03),title='number of\nrepeats',title_fontsize=5.6,fontsize=5.6,labelspacing=.55,handletextpad=.3,borderaxespad=0)
# f adeN lineages against their closest relatives
let('f',112,Y3-6); g=ax_(138,Y3,30,29); T_=H['adeN']; nf.rowbands(g,len(T_))
for i,r in enumerate(T_.itertuples()): g.plot([100*r.rel,100*r.own],[i,i],color='#D5D1E0',lw=2.2,solid_capstyle='round',zorder=1); g.plot(100*r.rel,i,'s',color=GR,ms=4,mec='white',mew=.4,label='closest relatives' if i==0 else None,zorder=2); g.plot(100*r.own,i,'o',color=OR,ms=4.6,mec='white',mew=.4,label='longer $\\it{adeN}$ repeat' if i==0 else None,zorder=3); g.text(108,i,f'{r.origins}',fontsize=5.8,va='center',ha='center')
g.text(108,-.95,'lineages',fontsize=5.6,va='center',ha='center',color='#5F5C6B'); g.set_yticks(range(len(T_))); g.set_yticklabels(T_.label); g.tick_params(axis='y',length=0); g.set_ylim(len(T_)-.5,-.5); g.set_xlim(0,102); g.set_xticks([0,50,100]); g.set_xlabel('Resistant, mean over lineages (%)'); g.legend(loc='lower center',bbox_to_anchor=(.12,1.1),ncol=2)
finish(fig,'Figure_8_porin_and_pump_repressors')
