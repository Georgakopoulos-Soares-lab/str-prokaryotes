# Supplementary Figure 18: structure of the TIGR02436 family
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
import os,sys,re,pickle,subprocess,collections,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon
N=INP+'/ncbi'
from Bio.PDB import MMCIFParser,PDBParser
from scipy.interpolate import splprep,splev
HT={'ins': ((0.9273, 0.8727, 0.9552), (0.1706, 0.121, 0.2045)), 'hp': ((0.519, 0.4425, 0.5687), (0.0148, 0.0098, 0.0201)), 'ar': ((0.0537, 0.0343, 0.0674), (0.0015, 0.0004, 0.0029)), 'ph': {'Bacteroidota': 52.18093699515347, 'Verrucomicrobiota': 34.84848484848485, 'Desulfobacterota': 0.0, 'Campylobacterota': 0.0, 'Pseudomonadota': 1.9830028328611897, 'Bacillota': 9.254992319508448, 'Cyanobacteriota': 25.806451612903224}}  # human-body values, see analysis/23
FH=N+'/fhb'; HB=N+'/hb'; P=FH+'/pdb'; nf.style(); MM=nf.MM; INK=nf.INK; FAM='#3B2F63'; HUM='#8F86C9'; CT='#8A8A8A'; ARM='#E35D6A'; ARM2='#F2B3B7'; H=62
F=pd.read_pickle(FH+'/F.pkl'); fig=plt.figure(figsize=(180*MM,H*MM))
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
def lab(l,x,y): fig.text(x/180,1-y/H,l,fontsize=8,fontweight='bold',va='center')
# structures
def usmat(x,y):
    m=np.array([[float(v) for v in l.split()[1:]] for l in open(FH+'/m.txt').read().split('\n')[2:5]]); return m[:,0],m[:,1:]
R=MMCIFParser(QUIET=True).get_structure('r',P+'/8ub7.cif')[0]; G=PDBParser(QUIET=True).get_structure('g',P+'/2gsc_pent.pdb')[0]; t,rot=usmat(P+'/2gsc_pent.pdb',P+'/8ub7_pent.pdb')
cA=[np.array([q['CA'].coord for q in c if 'CA' in q and q.id[1]<125]) for c in R if c.id in 'BCDEF']; gA=[np.array([q['CA'].coord for q in c])@rot.T+t for c in G]; AC=np.vstack(cA); rna=[]
for X in [np.array([q['P'].coord for q in R[c] if 'P' in q]) for c in 'GHI']:
    ix=np.flatnonzero(np.sqrt(((X[:,None]-AC[None])**2).sum(-1)).min(1)<13); rna+=[X[r] for r in np.split(ix,np.where(np.diff(ix)>1)[0]+1) if len(r)>3]
ctr=AC.mean(0); cc=np.array([c.mean(0) for c in cA])-ctr; z=np.linalg.svd(cc)[2][2]; z=z*np.sign(z@(np.vstack(rna).mean(0)-ctr)); e1=np.cross(z,[0,0,1.]); e1/=np.linalg.norm(e1); B=np.array([e1,np.cross(z,e1),z]); pr=lambda X:(X-ctr)@B.T
def tube(ax,chains,cols,lw,extra=()):
    seg=[]
    for X,c,w in [(pr(x),c,lw) for x,c in zip(chains,cols)]+[(pr(x),c,w) for x,c,w in extra]:
        for p in np.split(X,np.where(np.linalg.norm(np.diff(X,axis=0),axis=1)>(9 if w>lw else 4.6))[0]+1):
            if len(p)<4: continue
            tck,_=splprep(p.T,s=len(p)*1.2 if w==lw else 0); S=np.array(splev(np.linspace(0,1,len(p)*6),tck)).T; seg+=[(S[i:i+3,2].mean(),S[i:i+3],c,w) for i in range(0,len(S)-2,2)]
    zz=[s[0] for s in seg]; lo,hi=min(zz),max(zz)
    for d,S,c,w in sorted(seg,key=lambda s:s[0]):
        f=.35*(1-(d-lo)/(hi-lo)); col=np.array(matplotlib.colors.to_rgb(c))*(1-f)+f; ax.plot(S[:,0],S[:,1],color='white',lw=w+.8,solid_capstyle='butt',zorder=1); ax.plot(S[:,0],S[:,1],color=col,lw=w,solid_capstyle='round',zorder=1)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-43,43); ax.set_ylim(-48,42)
a=ax_(4,8,48,46); tube(a,gA,['#A9A3D3','#C5C1D6','#3B2F63','#6A5FB0','#8F86C9'],1.7); b=ax_(57,8,48,46); tube(b,cA,['#6B6B6B','#A8A8A8','#7F8890','#B9B9B9','#8E8678'],1.7,[(x,ARM,2.2) for x in rna])
for c in G:
    for q in c:
        if q.id[1] in (45,48): at='CZ' if q.id[1]==48 and 'CZ' in q else ('CD' if 'CD' in q else 'CB'); x=pr((q[at].coord@rot.T+t)[None])[0]; a.scatter(x[0],x[1],s=7,color='#C08A1E' if q.id[1]==48 else '#1F8A7D',edgecolor='white',lw=.4,zorder=5)
a.set_title('Family member, five copies',pad=1); b.set_title('Avd of a phage, with RNA',pad=1)
for x,cl,s in ((-41,'#C08A1E','Arg48'),(-14,'#1F8A7D','Gln45')): a.scatter(x,-46,s=8,color=cl); a.text(x+3,-46,s,va='center',fontsize=6)
b.plot([-41,-34],[-46,-46],color=ARM,lw=2.2); b.text(-31,-46,'RNA backbone',va='center',fontsize=6)
# similarity
m=pd.read_csv(FH+'/usalign.csv').set_index('f').m; TM=[('Other family member',.820,.851,FAM),('Avd with RNA',(.858+.777)/2,(.877+.804)/2,INK),('Avd alone',(.786+.719)/2,(.815+.804)/2,INK)]+[(l,m[k+'.pdb'],None,CT) for k,l in (('8c2h_E','Ca channel γ3 subunit'),('1x91_A','Pectinesterase inhibitor'),('5fig_A','Copper storage Csp3'),('4jea_A','Cytochrome b562'),('1i4y_A','Hemerythrin'))]
c=ax_(141,11,35,41)
for i,(l,x,y,cl) in enumerate(TM):
    c.plot(x,i,'o',ms=3.4,color=cl)
    if y: c.plot(y,i,'D',ms=3,mfc='white',mec=cl,mew=.7)
c.axvline(m.median(),color='#BBBBBB',lw=.6,ls='--',zorder=0); c.text(m.median()+.015,-.35,'median, 3,187 chains',fontsize=5.5,color='#6B6B6B',va='center')
c.set_yticks(range(len(TM))); c.set_yticklabels([r[0] for r in TM]); c.set_ylim(len(TM)-.4,-.75); c.set_xlim(.3,1); c.set_xticks([.4,.6,.8,1]); c.set_xlabel('TM-score to the family'); c.plot([],[],'o',ms=3.4,color=INK,label='Chain'); c.plot([],[],'D',ms=3,mfc='white',mec=INK,mew=.7,label='Five copies'); c.legend(loc='lower center',bbox_to_anchor=(.4,1.0),ncol=2)
for l,x,y0 in (('a',2,4),('b',55,4),('c',110,4)): lab(l,x,y0)
finish(fig,'Supplementary_Figure_18_tigr02436_structure')
