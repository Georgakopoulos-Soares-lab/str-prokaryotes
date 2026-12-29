# Supplementary Figure 1: genomes counted and species panel
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'
import pickle,numpy as np,matplotlib.pyplot as plt,matplotlib as mpl
from matplotlib.patches import Rectangle,FancyBboxPatch,FancyArrowPatch,Wedge,Circle
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
import natfig as nf
nf.style(); MM=nf.MM; H=68; INK=nf.INK; ORD,TREES=pickle.load(open(N+'/scr/tree.pkl','rb'))
fig=plt.figure(figsize=(82*MM,H*MM)); bg=fig.add_axes([0,0,1,1]); bg.set_xlim(0,82); bg.set_ylim(57.5+H,57.5); bg.axis('off')
def T(x,y,s,**k): k={**dict(fontsize=6,va='center',ha='left'),**k}; return bg.text(x,y,s,**k)
def L(l,x,y): bg.text(x,y,l,fontsize=8,fontweight='bold',va='center',ha='left')
C1_,C2_='#3B2F63','#8F86C9'; OFFC='#E35D6A'
def units(x,y,n,w=3.6,h=3.0,c=C1_,c2=C2_):
    for i in range(n): bg.add_patch(Rectangle((x+i*w,y-h/2),w-.25,h,fc=c if i%2==0 else c2,lw=0))
def dna(x0,x1,y,c='#9A9A9A',lw=1.0): bg.plot([x0,x1],[y,y],color=c,lw=lw,solid_capstyle='butt',zorder=0)
# b: genomes
def box(x,y,w,h,t,ec,fc,b=None,fs=6):
    bg.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.2',fc=fc,ec=ec,lw=.6)); 
    if b: T(x+w/2,y+h/2-2.0,b,ha='center',fontweight='bold',fontsize=fs); T(x+w/2,y+h/2+2.1,t,ha='center',fontsize=fs)
    else: T(x+w/2,y+h/2,t,ha='center',fontsize=fs)
def arr(a,b): bg.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=5,lw=.7,color='#666666',shrinkA=0,shrinkB=0))
box(8,61,31,10,'567,154 assemblies','#9A93BF','#F2F0F7',b='RefSeq'); box(43,61,31,10,'199,923 species clusters','#9A93BF','#F2F0F7',b='GTDB')
arr((23.5,71),(33,77)); arr((58.5,71),(49,77))
box(14,77,54,10,'938 million repeats','#9A9A9A','#F5F5F5',b='678,971 genomes, 2.7 Tb'); arr((41,87),(41,92))
box(8,92,66,9,'drafts compared with complete genomes of 1,492 species','#9A9A9A','#F5F5F5',b='Calibration')
for x,(n,c,a_) in zip((8,30.7,53.4),((11900,nf.FIN,'Complete genomes'),(25076,nf.ISO,'Drafts of isolates'),(76290,nf.MAG,'MAGs'))):
    arr((x+10.3,101),(x+10.3,104.5)); bg.add_patch(FancyBboxPatch((x,104.5),20.6,8.6,boxstyle='round,pad=0,rounding_size=1.2',fc='white',ec=c,lw=.8)); T(x+10.3,107.1,a_,ha='center',fontweight='bold',fontsize=5.8); T(x+10.3,110.7,f'{n:,} species',ha='center')
    arr((x+10.3,113.1),(x+10.3,116.3))
box(8,116.3,66,8.6,'one genome per species, analyzed together','#9A9A9A','#F5F5F5',b='113,266 species')
finish(fig,'Supplementary_Figure_1_genomes')
