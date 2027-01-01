# Supplementary Figure 38: known transposons that match the insertions in C. aponinum, or that carry TIGR02436 or GxxExxY
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
from matplotlib.patches import Polygon,PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties
E=pd.read_csv(HERE+'/inputs/transposon_elements.csv',keep_default_na=False); T=pd.read_csv(HERE+'/inputs/transposon_targets.csv')
HH=172; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH]); COL={'transposase':'#B9B3D6','TIGR02436':nf.FIN,'GxxExxY':nf.GCc}; mpl.rcParams['hatch.linewidth']=.6
def gene(ax,y,a,b,kind,h=.44):
    k=kind.replace('broken ',''); hd=min(80,(b-a)*.45); br=kind!=k
    ax.add_patch(Polygon([(a,y-h/2),(b-hd,y-h/2),(b,y),(b-hd,y+h/2),(a,y+h/2)],fc='white' if br else COL[k],ec='#7A70BB' if br else COL[k],lw=.7,hatch='/////' if br else None))
def element(ax,y,r,x0=0,left=True):
    L=r.length_bp; ax.plot([x0,x0+L],[y,y],color=nf.GREY,lw=.9,zorder=0); w=30
    for s,d in ((x0,1),(x0+L,-1))[0 if left else 1:]: ax.add_patch(Polygon([(s,y-.24),(s,y+.24),(s+d*w,y)],fc=nf.INK,ec=nf.INK,lw=.4))
    for g in [g for g in r.genes.split('; ') if g]: p,k=g.split(' ',1); u,v=map(int,p.split('-')); gene(ax,y,x0+u,x0+v,k)
def name(ax,x,y,l1,l2): ax.text(x,y-.17,l1,ha='right',va='center',fontsize=6.5); ax.text(x,y+.21,l2,ha='right',va='center',fontsize=6,color='#5F5C6B')
def key(ax,y,items,bar,x):
    for k,w in items: gene(ax,y,x,x+90,k,.36); ax.text(x+115,y,k,va='center',fontsize=6.5); x+=w
    ax.plot([x,x+bar],[y,y],color=nf.INK,lw=1.2); ax.text(x+bar+25,y,f'{bar} bp',va='center',fontsize=6.5)
# a: ends of the C. aponinum insertion and of transposons
a=ax_(0,7,180,62); A=E[E.panel=='a'].reset_index(drop=True); ref='CTGACGTTACGCA'; K=13.7; X=lambda mm:(mm-70)*K; a.set_xlim(X(0),X(180)); mx=1134
def ends(x,y,s):
    for i,c in enumerate(s): m=i<13 and (c==ref[i] or i==4 and c in 'CT'); a.text(x+i*17.5,y,c,ha='center',va='center',fontsize=6,family='DejaVu Sans Mono',color=nf.INK if m else '#8A8A8A',weight='bold' if m else 'normal')
for i,r in A.iterrows():
    left=bool(r.left_end); element(a,i,r,0 if left else 1105-r.length_bp,left); h=it('C. aponinum' if r.host.startswith('Cyano') else r.host); name(a,-345,i,h+' '+r.strain,r.element)
    if left: ends(-315,i,r.left_end)
    ends(mx+30,i,r.right_end_inverted)
a.set_ylim(5.5,-1.15); a.axis('off'); a.text(-315+8*17.5,-.78,'Left end',ha='center',va='center',fontsize=6.5); a.text(mx+30+8*17.5,-.78,'Right end (inverted)',ha='center',va='center',fontsize=6.5); key(a,-.78,(('TIGR02436',360),('transposase',380)),200,20)
# b: duplicated targets
fp=FontProperties(family='DejaVu Sans',weight='bold'); BC=dict(A=nf.FIN,C=nf.GCc,G=nf.ATc,T=nf.MAG)
for j,(g,t) in enumerate((('C. aponinum insertions',it('C. aponinum')+' insertions (N sites)'),('Full-length transposons','Full-length transposons (N copies)'))):
    b=ax_(26+j*84,80,62,25); S=T.target[T.group==g]; n=len(S)
    for i in range(7):
        f=S.str[i].value_counts()/n; H=max(0,2+(f*np.log2(f)).sum()-3/(2*np.log(2)*n)); y=0
        for c,v in f.sort_values().items():
            h=v*H
            if h<.01: continue
            q=TextPath((0,0),c,size=1,prop=fp); B=q.get_extents(); b.add_patch(PathPatch(Affine2D().translate(-B.x0,-B.y0).scale(.86/B.width,h/B.height).translate(i+.57,y).transform_path(q),fc=BC[c],lw=0)); y+=h
    b.set_xlim(.4,7.6); b.set_ylim(0,2); b.set_xticks(range(1,8)); b.set_yticks([0,1,2]); b.set_xlabel('Position in the duplicated target'); b.set_ylabel('Information (bits)'); b.set_title(t.replace('N',str(n)),fontsize=7)
# c: transposons that carry the genes
c=ax_(0,121,180,50); C=E[E.panel=='c'].reset_index(drop=True); K2=27; X=lambda mm:(mm-70)*K2; c.set_xlim(X(0),X(180))
for i,r in C.iterrows(): element(c,i,r); name(c,-70,i,it(r.host)+' '+r.strain.replace('GCF_030295425.1','(GCF_030295425.1)').replace('GCF_030846775.1','(GCF_030846775.1)'),r.element.replace('Nostoc',it('Nostoc'))); c.text(r.length_bp+60,i,r.target+(' at both ends' if r.target=='CTAG' else ''),va='center',fontsize=6)
c.set_ylim(4.5,-1.1); c.axis('off')
def key2(y,x):
    for k,w in (('transposase',650),('TIGR02436',650),('GxxExxY',560)): gene(c,y,x,x+170,k,.36); c.text(x+215,y,k,va='center',fontsize=6.5); x+=w
    c.plot([x,x+500],[y,y],color=nf.INK,lw=1.2); c.text(x+545,y,'500 bp',va='center',fontsize=6.5)
key2(-.75,0)
for l,x,y in (('a',2,4),('b',2,78),('c',2,118)): fig.text(x/180,1-y/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_38_transposons')
