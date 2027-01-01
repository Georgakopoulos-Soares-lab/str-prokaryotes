# Supplementary Figure 36: presence and absence of TIGR02436 insertions within species
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
from matplotlib.patches import Polygon,Rectangle
r=lambda n:pd.read_csv(f'{INP}/polymorphism_{n}.csv'); B,C,D,E,F,G,J=map(r,('share_variable','occupied_share','changes','elements_per_strain','repeat_units','matrix','junction_sequences'))
HH=212; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH]); V,GR,LV,RD=nf.FIN,'#9A9A9A','#C9C3E3','#F6C6CB'
# a: schematic, 1 unit = 1 mm
a=ax_(6,4,88,43); a.set_xlim(0,88); a.set_ylim(43,0); a.axis('off')
def gene(x,y,w,c,t,tc=nf.INK): a.add_patch(Polygon([(x,y-2),(x+w-2.5,y-2),(x+w,y),(x+w-2.5,y+2),(x,y+2)],color=c,lw=0)); a.text(x+w/2-.5,y,t,ha='center',va='center',fontsize=6,color=tc)
def bar(x,y,w,c): a.plot([x,x+w],[y,y],color=c,lw=1.8,solid_capstyle='butt')
a.text(2,2.2,'Occupied site',fontsize=7,va='center'); a.plot([2,64],[8]*2,color=nf.GREY,lw=.7,zorder=0); gene(3,8,17,'#D3D0E0','left gene'); gene(24,8,18,V,'TIGR02436','white'); gene(46,8,17,'#D3D0E0','right gene')
for x in (14,37): bar(x,13,12,nf.ISO); bar(x+2.5,14.8,12,nf.ISO)
bar(4,18.5,57,nf.GCc); a.text(66,13.9,'short reads over\nboth edges',fontsize=6,va='center'); a.text(66,18.7,'one long read',fontsize=6,va='center')
a.text(2,25.2,'Empty site',fontsize=7,va='center'); a.plot([13,53],[31]*2,color=nf.GREY,lw=.7,zorder=0); gene(14,31,17,'#D3D0E0','left gene'); gene(35,31,17,'#D3D0E0','right gene'); bar(26,36,12,nf.ISO); bar(28.5,37.8,12,nf.ISO); bar(15,41.5,36,nf.GCc)
a.text(66,36.9,'short reads over\nthe joined flanks',fontsize=6,va='center'); a.text(66,41.7,'one long read',fontsize=6,va='center')
b=ax_(128,6,46,35); nf.rowbands(b,4)
for i,(q,c,m) in enumerate(zip(B.itertuples(),(V,GR,V,V),'osoo')): nf.forest(b,[q.percent],[q.low95],[q.high95],[i],c,m,ms=3.5); b.text(q.high95+2,i,f'{q.variable:,}/{q.loci:,}',fontsize=6,va='center')
b.set_yticks(range(4),['TIGR02436,\nassemblies','control genes,\nassemblies','TIGR02436,\nshort reads','TIGR02436,\nlong reads']); b.set_ylim(3.6,-.6); b.set_xlim(0,72); b.set_xticks([0,20,40,60]); b.tick_params(axis='y',length=0); b.set_xlabel('Variable loci (%)')
def bars(x,v,ks,lab,xl,yl,yt,first=V):
    z=ax_(x,58,42,23); n=v.value_counts().reindex(ks,fill_value=0); z.bar(range(len(ks)),n,.78,color=[first]+[V]*(len(ks)-1)); z.set_xticks(range(len(ks)),lab); z.set_xlabel(xl); z.set_ylabel(yl); z.set_yticks(yt); z.set_ylim(0,yt[-1]*1.12); return z
c=ax_(16,58,42,23); c.hist(100*C.occupied_share,np.arange(0,101,10),color=V,edgecolor='white',lw=.5); c.set_xticks([0,25,50,75,100]); c.set_xlim(0,100); c.set_yticks([0,20,40,60]); c.set_ylabel('Variable loci'); c.set_xlabel('Strains with the insertion (%)')
bars(75,D.changes.clip(upper=6).astype(int),range(1,7),['1','2','3','4','5','6+'],'Fewest gains and losses','Variable loci',[0,100,200,300,400],GR)
bars(134,E.loci_with_complete_element.clip(upper=10),range(1,11),['1','2','3','4','5','6','7','8','9','10+'],'Loci with a complete insertion','Strains',[0,100,200,300])
f=ax_(58,94,116,38); K=F.drop_duplicates(['sp','locus','side','unit']).reset_index(drop=True); nf.rowbands(f,len(K))
for i,k in K.iterrows():
    n=F[(F.sp==k.sp)&(F.locus==k.locus)&(F.side==k.side)&(F.unit==k.unit)].copies.value_counts(); f.plot([n.index.min(),n.index.max()],[i,i],color=LV,lw=1,zorder=1); f.scatter(n.index,[i]*len(n),s=7*n.values,color=V,lw=0,zorder=2)
f.set_yticks(range(len(K)),[f'{it(k.sp)} ({k.unit})' for _,k in K.iterrows()]); f.tick_params(axis='y',length=0); f.set_ylim(len(K)-.4,-.6); f.set_xlim(0,36); f.set_xticks(range(0,36,5)); f.set_xlabel('Repeat units in one arm')
f.legend([f.scatter([],[],s=7*k,color=V,lw=0) for k in (1,3,6)],['1 strain','3 strains','6 strains'],loc='lower right',bbox_to_anchor=(1,1.0),ncols=3,handletextpad=.2,columnspacing=1.2,borderaxespad=.1)
g=ax_(28,145,146,30); N=list(G.columns[1:13])
for j,q in G.iterrows():
    for i,s in enumerate(N):
        v=q[s]
        if v in('occupied','empty'): g.add_patch(Rectangle((j-.42,i-.36),.84,.72,facecolor=V if v=='occupied' else 'white',edgecolor=V if v=='occupied' else GR,lw=.5))
        else: g.plot(j,i,'.',color=GR,ms=1.8)
g.set_xlim(-.6,len(G)-.4); g.set_ylim(11.6,-.6); g.set_yticks(range(12),N); g.tick_params(length=0); [s.set_visible(False) for s in g.spines.values()]
g.set_xticks(range(len(G)),['none' if x!=x else x for x in G.direct_repeat],rotation=90,fontfamily='DejaVu Sans Mono',fontsize=5); g.set_xlabel('Direct repeat at the edges of the insertion, one column per site')
g.legend([Rectangle((0,0),1,1,color=V),Rectangle((0,0),1,1,facecolor='white',edgecolor=GR,lw=.5),Line2D([],[],marker='.',ls='',color=GR,ms=3)],['occupied','empty','not resolved'],ncols=3,loc='lower right',bbox_to_anchor=(1,1.0),handlelength=1,columnspacing=1.2,borderaxespad=.1)
h=ax_(28,192,146,18); h.set_xlim(0,146); h.set_ylim(18,0); h.axis('off'); W1=1.5
def seq(x,y,s,col=nf.INK,bg=None):
    if bg: h.add_patch(Rectangle((x,y-.95),len(s)*W1,1.9,color=bg,lw=0,zorder=0))
    for k,q in enumerate(s): h.text(x+(k+.5)*W1,y,q,family='DejaVu Sans Mono',fontsize=5.5,color=col,ha='center',va='center')
    return x+len(s)*W1
for i,t in enumerate(['VKI22_RS02170','WEU38_RS12440','H6G11_RS12700','WEU38_RS17770']):
    q=J[J.gene==t].iloc[0]; n=len(q.direct_repeat); x0=8+(8-n)*W1
    for o,name in ((1,q.strain),(0,q.empty_strain)):
        y=1.2+4.5*i+(0 if o else 2); h.text(5,y,name,ha='right',va='center',fontsize=6); x=seq(x0,y,q.left_flank[-(n+12):-n]); x=seq(x,y,q.direct_repeat,bg=RD); e=x+.4+10*W1+13+10*W1+.4+n*W1
        if o: x=seq(x+.4,y,q.element_start[:10],'white',V); h.text(x+6.5,y,f'{q.length} bp',ha='center',va='center',fontsize=6); x=seq(x+13,y,q.element_end[-10:],'white',V); seq(x+.4,y,q.direct_repeat,bg=RD)
        else: h.plot([x+.8,e-.8],[y,y],color=GR,lw=.6,ls=(0,(2,2)))
        seq(e,y,q.right_flank[n:n+12])
for l,x,y in (('a',3,3.2),('b',103,3.2),('c',3,54),('d',62,54),('e',121,54),('f',3,90.5),('g',3,141.5),('h',3,189)): fig.text(x/180,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_36_insertion_polymorphism')
