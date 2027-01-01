# Supplementary Figure 37: broken genes, isolates of one patient and sputum support the contractions in mexB and pirA
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
import matplotlib.patheffects as pe
rd=lambda n:pd.read_csv(HERE+f'/inputs/transport_{n}.csv'); GN,OG,WP,DT,SR,SS=[rd(n) for n in ('genes','origins','within_patients','dates','sputum_repeats','sputum_samples')]
HH=176; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FIN,OR,GREY='#3B2F63' if not hasattr(nf,'FIN') else nf.FIN,'#C2374B','#C9C6D8'; halo=[pe.withStroke(linewidth=1.6,foreground='white')]
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
def head(x,y,s): fig.text(x/180,1-y/HH,s,fontsize=7,va='center')
sq=lambda v:np.log2(np.asarray(v,float)+1); tk=[0,3,10,30,100,300]
# a: origins of a broken gene in the two groups
a=ax_(14,10,60,56); g=GN[GN.tested]; x,y=g.origins_other_without_repeat,g.origins_chronic_without_repeat; rg=np.random.default_rng(0); j=lambda n:rg.uniform(-.13,.13,n); a.scatter(sq(x)+j(len(g)),sq(y)+j(len(g)),s=3,color=GREY,lw=0,rasterized=True,zorder=1)
t=np.linspace(0,400,400); b=y.sum()/x.sum(); a.plot(sq(t),sq(t*b),color=nf.GREY,lw=.7,ls=(0,(4,3)),zorder=0)
LB=dict(mucA=(5,2,'left'),mexA=(-5,3,'right'),mexB=(-3,8,'right'),oprM=(-5,0,'right'),pirA=(5,-5,'left'),pirR=(5,0,'left'),mexR=(3,-8,'center'),nalC=(-5,-6,'right'),nalD=(5,2,'left'))
TG=dict(PA3721='nalC',PA3574='nalD',PA0929='pirR')
for r in g.itertuples():
    n=TG.get(r.locus_tag,r.gene)
    if n in LB: X,Y=sq(r.origins_other_without_repeat),sq(r.origins_chronic_without_repeat); c=OR if n in('mexR','nalC','nalD') else FIN; a.scatter([X],[Y],s=17,color=c,edgecolor='white',lw=.4,zorder=3); a.annotate(it(n),(X,Y),xytext=LB[n][:2],textcoords='offset points',ha=LB[n][2],va='center',fontsize=6.5,color=c,zorder=4,path_effects=halo)
a.set_xticks(sq(tk),tk); a.set_yticks(sq(tk),tk); a.set_xlim(-.3,8.4); a.set_ylim(-.3,8.4); a.set_xlabel('Origins of a broken gene, other isolates'); a.set_ylabel('Origins of a broken gene, chronic lung infection')
# b: positions
q=ax_(98,10,76,56); ns=['mexA','mexB','oprM','pirA','pirR']; mx=max(OG.length_bp[OG.gene.isin(ns)])/3
for i,n in enumerate(ns):
    o=OG[OG.gene==n]; L=o.length_bp.iloc[0]/3; q.add_patch(plt.Rectangle((0,i-.05),L,.1,color='#D9D6E6',lw=0,zorder=1)); q.text(-14,i,it(n),ha='right',va='center',fontsize=6.5)
    for s,sg,c in (('chronic lung infection',-1,FIN),('other',1,OR)): v=(o[o.source==s].position_bp//24).value_counts(); q.vlines(v.index*8+4,i+sg*.05,i+sg*(.05+.36*np.log2(v.values+1)/6),color=c,lw=.9)
    r=o[o.at_the_repeat]
    if len(r): p=r.position_bp.mode()[0]/3; k=(o[o.source=='chronic lung infection'].position_bp//24).value_counts().max(); q.annotate('five-base repeat',(p,i-.07-.36*np.log2(k+1)/6),xytext=(6,1),textcoords='offset points',fontsize=6,va='center',ha='left')
q.set_ylim(len(ns)-.45,-.72); q.set_xlim(-2,mx*1.02); q.set_yticks([]); q.spines['left'].set_visible(False); q.set_xlabel('Residue at which the protein is broken'); q.legend([Line2D([],[],color=FIN,lw=1.4),Line2D([],[],color=OR,lw=1.4)],['chronic lung infection','other isolates'],loc='upper right',bbox_to_anchor=(1,1.1),ncol=2,handlelength=1)
# c and e: repeats by number of patients
def ranks(c,v,off,xl):
    k=v.value_counts().sort_index(); c.bar(k.index,k.values,width=.8,color=GREY,lw=0); c.set_yscale('log'); c.set_ylim(.6,6000); c.set_yticks([1,10,100,1000],['1','10','100','1,000']); c.minorticks_off(); c.set_xlabel(xl); c.set_ylabel('Repeats')
    for n,val in off.items(): z=k.get(val,1); c.bar([val],[z],width=.8,color=FIN,lw=0)
    seen={}
    for n,val in off.items(): h=k.get(val,1)*(1.7*2.6**seen.get(val,0)); seen[val]=seen.get(val,0)+1; c.text(val,h,it(n),ha='center',va='center',fontsize=6.5,color=FIN)
at=lambda T,c:{n:int(T[T.gene==n][c].max()) for n in ('mucA','pirA','mexB')}
c=ax_(14,84,46,38); ranks(c,WP.both,at(WP,'both'),'Patients with both lengths')
# d: dated isolates
d=ax_(98,84,76,38); DT['date']=pd.to_datetime(DT.date); y=0; mid=[]
for n in ('pirA','mexB'):
    z=DT[DT.gene==n]; y0=y
    for p,v in sorted(z.groupby('patient'),key=lambda t:(t[1].date.max()-t[1].date.min())): t=(v.date-v.date.min()).dt.days/365.25; d.plot([0,t.max()],[y,y],color='#D9D6E6',lw=.8,zorder=1); e=v.contracted.values.astype(bool); d.scatter(t[~e],[y]*(~e).sum(),s=12,color='white',edgecolor=FIN,lw=.7,zorder=2); d.scatter(t[e],[y]*e.sum(),s=12,color=FIN,edgecolor='white',lw=.3,zorder=3); y+=1
    d.text(-.03,(y0+y-1)/2,it(n),transform=d.get_yaxis_transform(),ha='right',va='center',fontsize=6.5); y+=.8
d.set_ylim(y-.6,-.8); d.set_yticks([]); d.spines['left'].set_visible(False); d.set_xlabel('Years since the first dated isolate'); d.legend([Line2D([],[],ls='',marker='o',ms=3.6,mfc='white',mec=FIN,mew=.7),Line2D([],[],ls='',marker='o',ms=3.6,mfc=FIN,mec='white',mew=.3)],['five bases','four bases'],loc='lower right')
# e, f: sputum
e=ax_(14,140,46,28); ranks(e,SR.patients_with_loss,at(SR,'patients_with_loss'),'Patients with contracted reads in sputum')
f=ax_(98,140,76,28); rg=np.random.default_rng(1)
for i,n in enumerate(('mucA','pirA','mexB')): v=100*SS[SS.gene==n].share; f.scatter(v,i+rg.uniform(-.27,.27,len(v)),s=7,color=[FIN if h>=10 else GREY for h in v],lw=0,alpha=.85)
f.axvline(10,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); f.set_ylim(2.55,-.55); f.set_yticks(range(3),[it(n) for n in ('mucA','pirA','mexB')]); f.tick_params(axis='y',length=0); f.set_xlim(-2,102); f.set_xlabel('Contracted reads in the sample (%)'); f.set_title('One point per sample; some patients gave several',fontsize=6,pad=2)
for l,x,y_ in (('a',2,5),('b',84,5),('c',2,79),('d',84,79),('e',2,135),('f',84,135)): fig.text(x/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_37_mexB_and_pirA')
