# Supplementary Figure 14: 74 genes for repair, uptake and exchange against five repeat measures, over all annotated species
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
K=load('gene_screen_details'); R=K['repair']; HH=212; fig=plt.figure(figsize=(150*nf.MM,HH*nf.MM)); W=150
def ax_(x,y,w,h): return fig.add_axes([x/W,1-(y+h)/HH,w/W,h/HH])
sy=list(dict.fromkeys(R.system)); q=R.set_index(['y','gene']); pos={}; y=0; mid=[]
for s in sy: g=list(dict.fromkeys(R[R.system==s].gene)); t0=y; [pos.__setitem__(k,y+i) for i,k in enumerate(g)]; y+=len(g); mid.append((s,(t0+y-1)/2,t0)); y+=.7
top,h=20,181; a=ax_(56,top,46,h); z=q.loc['y_arrays'].loc[list(pos)]; nf.forest(a,2**z.b,2**(z.b-1.96*z.s),2**(z.b+1.96*z.s),list(pos.values()),nf.FIN,'o',fill=(z.q<.05).values,ms=3)
nf.logt(a,'x',[.5,.7,1,1.4,2]); a.set_xlim(.45,2.4); one(a); a.set_ylim(y-.6,-.8); pl=('type I RM','relaxase','transposase','integrase'); a.set_yticks(list(pos.values()),[k if k in pl else it(k.replace(' pilus',''))+(' pilus' if 'pilus' in k else '') for k in pos]); a.tick_params(axis='y',length=0); a.set_xlabel('STR loci in species with the gene\nrelative to species without it')
import textwrap
for i,(s,m,t0) in enumerate(mid):
    fig.text(3/W,1-(top+h*(m+.8)/(y+.2))/HH,textwrap.fill(s.replace('defence','defense').replace('and translesion synthesis','and translesion synthesis'),20),fontsize=6,va='center',color='#5F5F5F')
    if i: a.axhline(t0-.85,color='#DDDDDD',lw=.5,zorder=0)
b=ax_(109,top,34,h); C=nf.MEAS[:5]; g=lambda r,m:(lambda v:(v.b/v.s,v.q))(q.loc[(m,r)]) if (m,r) in q.index else None
rows=list(pos); sm=None
from matplotlib.colors import LinearSegmentedColormap,Normalize
cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#F4F2F7','#A79FD3','#3B2F63']); nr=Normalize(-6,6)
for k in rows:
    for j,(m,_) in enumerate(C): v=g(k,m); b.scatter(j,pos[k],s=5+30*min(abs(v[0]),6)/6,color=cm(nr(v[0])),edgecolor=nf.INK if v[1]<.05 else '#BBB7C8',lw=.9 if v[1]<.05 else .3)
b.set_ylim(y-.6,-.8); b.set_xlim(-.6,4.6); b.set_yticks([]); b.xaxis.tick_top(); b.set_xticks(range(5),[c[1] for c in C],rotation=40,ha='left',rotation_mode='anchor'); b.tick_params(length=0); [s.set_visible(False) for s in b.spines.values()]
nf.zkey(fig,[112/W,1-(HH-5)/HH,28/W,2/HH],mpl.cm.ScalarMappable(nr,cm))
for l,x in (('a',2),('b',106)): fig.text(x/W,1-4/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_14_repair_measures')
