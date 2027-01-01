# Figure 1: genome size and temperature predict the number of arrays but not their length
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'
import pickle,numpy as np,matplotlib.pyplot as plt,matplotlib as mpl
from matplotlib.patches import Rectangle,FancyBboxPatch,FancyArrowPatch,Wedge,Circle
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
import natfig as nf
nf.style(); MM=nf.MM; H=178; INK=nf.INK; ORD,TREES=pickle.load(open(N+'/scr/tree.pkl','rb'))
fig=plt.figure(figsize=(180*MM,H*MM)); bg=fig.add_axes([0,0,1,1]); bg.set_xlim(0,180); bg.set_ylim(H,0); bg.axis('off')
def T(x,y,s,**k): k={**dict(fontsize=6,va='center',ha='left'),**k}; return bg.text(x,y,s,**k)
def L(l,x,y): bg.text(x,y,l,fontsize=8,fontweight='bold',va='center',ha='left')
C1_,C2_='#3B2F63','#8F86C9'; OFFC='#E35D6A'
def units(x,y,n,w=3.6,h=3.0,c=C1_,c2=C2_):
    for i in range(n): bg.add_patch(Rectangle((x+i*w,y-h/2),w-.25,h,fc=c if i%2==0 else c2,lw=0))
def dna(x0,x1,y,c='#9A9A9A',lw=1.0): bg.plot([x0,x1],[y,y],color=c,lw=lw,solid_capstyle='butt',zorder=0)
# a: the repeat, the two quantities and the effect in a gene
L('a',1.5,5)
dna(8,74,13); units(17,13,5,w=9.8,h=4.2)
for i in range(5): bg.text(17+9.8*i+4.78,13,'GGCAGTA',fontsize=5,color='white',ha='center',va='center')
T(21.8,8.0,'unit',ha='center'); bg.plot([17.2,26.4],[9.9,9.9],color=INK,lw=.5); T(53,8.0,'STR locus: 5–9 bp unit, at least four copies',ha='center')
T(8,20.5,'Number of repeats in a genome',fontweight='bold')
for y,n,s in ((26,3,3),(31,13,4)):
    dna(8,38,y); r=np.random.default_rng(s); xs=np.linspace(11,35,n)+r.uniform(-.7,.7,n)*(1 if n>5 else 3); 
    for x in xs: bg.add_patch(Rectangle((x-.45,y-1.4),.9,2.8,fc=C1_,lw=0))
T(8,38.2,'Units in a repeat',fontweight='bold')
dna(8,38,43.5); units(17,43.5,4,w=2.4,h=2.8); dna(8,38,48.5); units(12,48.5,9,w=2.4,h=2.8)
T(44,20.5,'Effect in a gene',fontweight='bold')
def gene(y,n,on,lab):
    x0=44; e=74 if on else 62; bg.add_patch(mpl.patches.Polygon([(x0,y-1.7),(e-2,y-1.7),(e,y),(e-2,y+1.7),(x0,y+1.7)],fc='#E6E3F0' if on else '#FBE1E1',ec=C1_ if on else OFFC,lw=.5)); units(47,y,n,w=1.6,h=2.4)
    if not on: dna(62.4,74,y,'#BBBBBB'); 
    T(44,y+4.0,lab,fontsize=5.6)
gene(26,5,True,'5 units: gene intact'); gene(36,6,False,'6 units: frame shifted, early stop'); gene(46,8,True,'8 units: gene intact')
# b: tree of orders
L('b',81,5); S=100; ax=fig.add_axes([80.5/180,1-(6+S+1)/H,S/180,(S+1)/H]); Rr_=1.56; ax.set_xlim(-Rr_,Rr_); ax.set_ylim(-Rr_,Rr_); ax.set_aspect('equal'); ax.axis('off')
tips=[]; pos={}; tipo=ORD.reset_index().set_index('tip'); segs=[]; arcs=[]; gap=np.radians(7); 
def order_tips(root,C):
    st=[root]; out=[]
    size={}
    post=[]; s2=[root]
    while s2: i=s2.pop(); post.append(i); s2+=C[i]
    for i in reversed(post): size[i]=1 if not C[i] else sum(size[j] for j in C[i])
    while st:
        i=st.pop()
        if not C[i]: out.append(i)
        else: st+=sorted(C[i],key=lambda j:size[j])
    return out,post
OT_=[]; 
for d_ in ('Bacteria','Archaea'): r_,T_,C_,lab_=TREES[d_]; t_,post=order_tips(r_,C_); OT_.append((d_,r_,T_,C_,lab_,t_,post))
ntot=sum(len(z[5]) for z in OT_); step=(2*np.pi-2*gap-np.radians(14))/ntot; a0=np.pi/2-np.radians(10); ang={}; cur=a0
for d_,r_,T_,C_,lab_,t_,post in OT_:
    th={}
    for t in t_: th[t]=cur; ang[lab_[t]]=cur; cur-=step
    cur-=gap
    dep={r_:0.}; 
    for i in post: 
        if T_[i][0] is not None: dep[i]=dep[T_[i][0]]+T_[i][1]
    for i in reversed(post):
        if C_[i]: th[i]=(min(th[j] for j in C_[i])+max(th[j] for j in C_[i]))/2
    # radius by rank (even spacing from the tips), which keeps short deep branches readable
    ht={}
    for i in reversed(post): ht[i]=0 if not C_[i] else 1+max(ht[j] for j in C_[i])
    hm=ht[r_]; rad={i:1.0-0.86*(ht[i]/hm)**.62 for i in post}
    for i in post:
        p=T_[i][0]
        if p is None: segs.append([(0.02*np.cos(th[i]),0.02*np.sin(th[i])),(rad[i]*np.cos(th[i]),rad[i]*np.sin(th[i]))]); continue
        segs.append([(rad[p]*np.cos(th[i]),rad[p]*np.sin(th[i])),(rad[i]*np.cos(th[i]),rad[i]*np.sin(th[i]))])
    for i in post:
        if C_[i]:
            A=np.linspace(min(th[j] for j in C_[i]),max(th[j] for j in C_[i]),30); arcs.append(np.column_stack([rad[i]*np.cos(A),rad[i]*np.sin(A)]))
ax.add_collection(LineCollection(segs+arcs,colors='#7A7A7A',lw=.35))
cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#F7F4F7','#B7B0DD','#3B2F63']); nrm=mpl.colors.Normalize(-3,3)
q=tipo; phs=q.ph.str.replace(r'_[A-Z]+$','',regex=True); 
for t,a in ang.items():
    r=q.loc[t]; d0,d1=np.degrees(a-step/2),np.degrees(a+step/2); ax.add_patch(Wedge((0,0),1.12,d0,d1,width=.09,fc=cm(nrm(r.e)),lw=0))
    x=1.15; 
    for l,c in (('Finished',nf.FIN),('Isolate draft',nf.ISO),('MAG',nf.MAG)):
        pass
    h=.20*np.log10(r.n)/4; tot=r['Finished']+r['Isolate draft']+r['MAG']
    for l,c in (('Finished',nf.FIN),('Isolate draft',nf.ISO),('MAG',nf.MAG)):
        w=h*r[l]/tot
        if w>0: ax.add_patch(Wedge((0,0),x+w,d0,d1,width=w,fc=c,lw=0)); x+=w
# phylum names around the circle
ks=sorted(ang.items(),key=lambda z:-z[1]); runs=[]; 
for t,a in ks:
    p=phs[t]
    if runs and runs[-1][0]==p: runs[-1][2]=a; runs[-1][3]+=1
    else: runs.append([p,a,a,1])
for p,a,b_,n in runs:
    if n>=10 and p not in set(q[q.dom=='Archaea'].ph):
        A=np.linspace(a+step*.4,b_-step*.4,40); ax.plot(1.385*np.cos(A),1.385*np.sin(A),color=INK,lw=.7,solid_capstyle='butt'); m=(a+b_)/2; dg=np.degrees(m); top_=np.sin(m)>0; ax.text(1.425*np.cos(m),1.425*np.sin(m),p,fontsize=5.6,rotation=dg-90 if top_ else dg+90,rotation_mode='anchor',ha='center',va='bottom' if top_ else 'top')
aa=[a for t,a in ang.items() if q.loc[t].dom=='Archaea']; A=np.linspace(max(aa)+step*.4,min(aa)-step*.4,40); ax.plot(1.385*np.cos(A),1.385*np.sin(A),color=INK,lw=.7); m=np.mean(aa); ax.text(1.425*np.cos(m),1.425*np.sin(m),'Archaea',fontsize=5.6,fontweight='bold',rotation=np.degrees(m)-90,rotation_mode='anchor',ha='center',va='bottom')
cax=fig.add_axes([88/180,1-(116.2)/H,26/180,2.2/H]); cb=fig.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=cax,orientation='horizontal'); cb.set_ticks([-3,-2,-1,0,1,2,3],labels=['⅛','¼','½','1','2','4','8']); cb.outline.set_visible(False); cax.tick_params(length=1.5,labelsize=5.6); bg.text(88,111.6,'STR loci relative to expected',fontsize=6,va='center')
bg.text(127,111.6,'Species in the order (log scale)',fontsize=6,va='center')
for x,(l,c) in zip((127,143,156.5),(('Complete',nf.FIN),('Drafts',nf.ISO),('MAGs',nf.MAG))): bg.add_patch(Rectangle((x,114.0),2.2,2.2,fc=c,lw=0)); bg.text(x+3,115.2,l,fontsize=5.8,va='center')

# c, d: genome size and growth temperature
def axm(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
d_=load('Figure_2_size_temperature'); AL,S=d_['AL'],d_['S']; LSH={'Finished':('Complete genomes',nf.FIN,'o'),'Isolate draft':('Draft genomes',nf.ISO,'s'),'MAG':('Metagenome-assembled',nf.MAG,'^')}; PE=load('pooled_effects')
L('c',1.5,62); a=axm(14,66,50,47)
hb=a.hexbin(AL.bp/1e6,np.where(AL.arr==0,.4,AL.arr),xscale='log',yscale='log',gridsize=(40,26),mincnt=1,bins='log',cmap='Greys',linewidths=0,extent=(np.log10(.4),np.log10(16),np.log10(.3),np.log10(5000)),vmin=.35,rasterized=True)
for l in LSH:
    q=AL[AL.layer==l]; bn=np.quantile(q.bp/1e6,np.linspace(0,1,13)); m_=q.groupby(pd.cut(q.bp/1e6,bn,include_lowest=True),observed=True).agg(x=('bp',lambda v:v.median()/1e6),y=('arr',lambda v:np.exp(np.log(v+.5).mean())-.5)); a.plot(m_.x,m_.y.clip(lower=.4),color=LSH[l][1],marker=LSH[l][2],ms=3,lw=1,label=LSH[l][0],mec='white',mew=.3)
nf.logt(a,'x',[.5,1,2,5,10]); nf.logt(a,'y',[.4,1,10,100,1000],['0','1','10','100','1,000']); a.set_xlim(.4,16); a.set_ylim(.3,5000); a.set_xlabel('Genome size (Mb)'); a.set_ylabel('STR loci per genome'); a.legend(loc='upper left',title='Geometric mean',title_fontsize=6,alignment='left')
cx=axm(66.5,72,1.8,30); cb=fig.colorbar(hb,cax=cx); cb.outline.set_linewidth(.4); cb.set_ticks([1,10,100,1000]); cb.set_ticklabels(['1','10','100','1,000']); cb.minorticks_off(); cx.tick_params(labelsize=5.6,length=1.5); cx.set_title('species',fontsize=5.6,pad=3,loc='left')
L('d',1.5,125); b=axm(14,129,55,37)
t=PE['temperature']; t=t[t.set=='all']; b.fill_between(t.t,2**t.lo,2**t.hi,color='#D9D5EB',lw=0,zorder=1); b.plot(t.t,2**t.e,'o-',ms=3.6,lw=1,color=nf.FIN,zorder=2); b.text(.98,.95,f'{int(t.n.sum()):,} species',transform=b.transAxes,ha='right',va='top',fontsize=6)
b.axhline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(b,'y',[.25,.5,1,2]); b.set_xticks([0,20,40,60,80,100]); b.set_xlabel('Growth temperature (°C)'); b.set_ylabel('STR loci relative to\nexpectation')
# e: number against length
B_=PE['classes']; B_=B_[B_.set=='all']; L('e',81,125)
PR=['Genome size','Growth temperature','Toxin-antitoxin','Restriction-modification','Transposase, integrase','Phage']; PN=['Genome size','Growth temperature','Toxin–antitoxin genes','Restriction–modification genes','Transposase, integrase genes','Phage genes']; yb=np.arange(6)[::-1]
for j,(o,tt) in enumerate((('Number of arrays','Number of STR loci'),('Units per array','Share of long STR loci'))):
    e=axm(118+j*31,129,28,37)
    q=B_[B_.outcome==o].set_index('pred').loc[PR]; nf.forest(e,q.b,q.b-1.96*q.se,q.b+1.96*q.se,yb,nf.FIN,'o',fill=(q.p<.05).values,ms=4)
    e.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); e.set_xlim(-.2,.52); e.set_xticks([0,.25,.5],['0','0.25','0.5']); e.set_ylim(-.6,5.6); e.set_title(tt,fontsize=6.5); e.tick_params(axis='y',length=0); e.set_yticks(yb,PN if j==0 else [])
    for i in range(1,6,2): e.axhspan(i-.5,i+.5,color=nf.ROWB,lw=0,zorder=-1)
T(147.5,173.5,'Effect (s.d. per s.d.)',ha='center',fontsize=7)
finish(fig,'Figure_1_number_not_length')
