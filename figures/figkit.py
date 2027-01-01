# shared by all figure scripts: style, small helpers, inputs and saving
import os,sys,re,glob,json,collections,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats
HERE=os.path.dirname(os.path.abspath(__file__)); INP=os.path.join(HERE,'inputs'); SRC=os.path.join(HERE,'src'); sys.path.insert(0,SRC)
import natfig as nf; nf.style(); sys.path.insert(0,HERE); from inputio import load as npz
OUTDIR=os.environ.get('FIGURE_OUT',os.path.join(HERE,'redrawn'))
class Saved:   # stored results of regressions that need the full tree; the calls are in analysis/27 and src/strlib.py
    def __init__(s,calls): s.c={k:list(v) for k,v in calls.items()}
    def __getattr__(s,k):
        q=s.__dict__['c'][k]; return lambda *a,**w: q.pop(0)
NEWCOL={'FINISHED GENOMES':'Complete genomes','ISOLATE DRAFTS':'Draft genomes','#0B3C6F':nf.FIN,'#3B9AD1':nf.ISO,'#D9731A':nf.MAG,'#7A3E9D':nf.GCc,'#9ECAE1':'#BDB7E0','#4292C6':'#7A70BB','#08519C':nf.FIN,'#FDAE6B':'#F5B9BD','#F16913':'#E9808A','#D94801':'#D04457','#8C2D04':'#8E2436','#3F007D':nf.GCc}   # stored tables name the first palette
def recolour(o):
    if isinstance(o,str): return NEWCOL.get(o.upper(),o)
    if isinstance(o,dict): return {k:recolour(v) for k,v in o.items()}
    return type(o)(recolour(v) for v in o) if isinstance(o,(list,tuple)) else o
def load(name):
    d=npz(os.path.join(INP,name+'.npz'))
    if 'S_calls' in d: d['S']=Saved(d.pop('S_calls'))
    return {k:(recolour(v) if k in ('LSH','cl_','UC') else v) for k,v in d.items()}
def bands(ax,n): [ax.axhspan(i-.5,i+.5,color=nf.ROWB,lw=0,zorder=-1) for i in range(1,n,2)]
one=lambda ax,ls='x': (ax.axvline if ls=='x' else ax.axhline)(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0)
it=lambda s:r'$\it{'+s.replace(' ',r'\ ')+'}$'
# math text sets the space of an italic name too wide: use the width of an ordinary space
_set=mpl.text.Text.set_text; _IT=re.compile(r'(\\(?:mathit|it)\{)([^{}$]*)(?=\})')
_DASH=lambda s:s.replace('–','-') if isinstance(s,str) else s   # plain hyphens throughout the paper
mpl.text.Text.set_text=lambda self,s: _set(self,_DASH(_IT.sub(lambda m:m[1]+m[2].replace('~',r'\ ').replace(r'.\ ',r'.\hspace{0.09}').replace(r'\ ',r'\hspace{0.27}'),s)) if isinstance(s,str) and '$' in s else _DASH(s))
def align_letters(fig,tx=11,ty=9):
    """panel letters that nearly share a column or a row are moved onto one line (tolerance in points)"""
    fig.canvas.draw(); L=[t for a in [fig]+fig.axes for t in a.texts if len(t.get_text())==1 and t.get_text().islower() and t.get_fontweight()=='bold' and t.get_fontsize()>=8]
    if len(L)<2: return
    k=72/fig.dpi; B=[t.get_window_extent() for t in L]; X=np.array([b.x0*k for b in B]); Y=np.array([b.y0*k for b in B])
    def snap(v,tol,pick):
        o=np.argsort(v); g=[[o[0]]]; [g[-1].append(i) if v[i]-v[g[-1][0]]<=tol else g.append([i]) for i in o[1:]]; r=v.copy()
        for q in g: r[q]=pick(v[q])
        return r
    for t,b,dx,dy in zip(L,B,snap(X,tx,min)-X,snap(Y,ty,max)-Y):
        x,y=fig.transFigure.inverted().transform((b.x0+dx/k,b.y0+dy/k)); fig.text(x,y,t.get_text(),fontsize=8,fontweight='bold',ha='left',va='bottom'); t.set_visible(False)
def finish(fig,name,dpi=600):
    align_letters(fig); os.makedirs(OUTDIR,exist_ok=True)
    fig.savefig(f'{OUTDIR}/{name}.png',dpi=dpi); fig.savefig(f'{OUTDIR}/{name}.pdf'); plt.close('all')
