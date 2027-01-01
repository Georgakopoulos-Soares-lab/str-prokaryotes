# shared look for all figures: 180 mm wide, 5-7 pt sans-serif, thin rules, vector text
import matplotlib as mpl, matplotlib.pyplot as plt, numpy as np
MM=1/25.4; W=180*MM
FIN='#3B2F63'; ISO='#8F86C9'; MAG='#E35D6A'; GREY='#8A8A8A'; LG='#CFCFCF'; ACC='#B3364A'; INK='#222222'; GCc='#1F8A7D'; ATc='#C08A1E'
LAY=[('Finished',FIN,'o'),('Isolate drafts',ISO,'s'),('MAGs',MAG,'^')]
def style():
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','Liberation Sans','DejaVu Sans'],'font.size':6.5,'axes.labelsize':7,'axes.titlesize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,
     'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.minor.width':.4,'ytick.minor.width':.4,'xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.minor.size':1.3,'ytick.minor.size':1.3,'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':2.5,
     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':INK,'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'legend.frameon':False,'legend.handletextpad':.4,'legend.columnspacing':1.1,'legend.borderaxespad':.2,'legend.labelspacing':.3,
     'lines.linewidth':.9,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.dpi':600,'figure.dpi':150,'savefig.bbox':'standard','axes.titlelocation':'left','axes.titlepad':4,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold'})
def letter(ax,s,dx=-9,dy=5):  # offset in points from the axes' top-left corner
    ax.annotate(s,(0,1),xycoords='axes fraction',xytext=(dx,dy),textcoords='offset points',fontsize=8,fontweight='bold',ha='right',va='bottom',annotation_clip=False)
def logt(ax,which,vals,labs=None):
    a=ax.xaxis if which=='x' else ax.yaxis; (ax.set_xscale if which=='x' else ax.set_yscale)('log'); a.set_major_locator(mpl.ticker.FixedLocator(vals)); a.set_major_formatter(mpl.ticker.FixedFormatter(labs or [f'{v:g}' for v in vals])); a.set_minor_locator(mpl.ticker.NullLocator())
def forest(ax,x,lo,hi,y,c,m='o',fill=None,ms=3.4,lw=.8,label=None):
    x,lo,hi,y=map(np.asarray,(x,lo,hi,y)); ax.hlines(y,lo,hi,color=c,lw=lw,zorder=2); fill=np.ones(len(x),bool) if fill is None else np.asarray(fill)
    if fill.any(): ax.plot(x[fill],y[fill],m,ms=ms,color=c,mew=.7,zorder=3,label=label)
    if (~fill).any(): ax.plot(x[~fill],y[~fill],m,ms=ms,mfc='white',mec=c,mew=.7,zorder=3,label=label if not fill.any() else None)

from matplotlib.patches import Rectangle, FancyBboxPatch
KEEP='#D9D5EB'; LOSTC='#F5B9BE'; ROWB='#F6F5FA'; REPB='#1A1A1A'
def rowbands(ax,n,first=0):
    for i in range(first,n,2): ax.axhspan(i-.5,i+.5,color=ROWB,lw=0,zorder=-2)
def picture(fig,box,path,crop=None,zorder=1):
    """a rendered picture in a box given in figure fractions, centred, without distortion"""
    from PIL import Image
    im=Image.open(path).convert('RGBA'); im=im.crop(crop) if crop else im; a=fig.add_axes(box,zorder=zorder); a.imshow(np.asarray(im),interpolation='lanczos'); a.set_facecolor('none'); a.axis('off'); a.set_anchor('C'); return a
def tiles(ax,x,y,w,h,units,col,fs=5,tc='white',gap=.3):
    """one rounded tile per repeat unit; col is one colour or one per tile"""
    for i,u in enumerate(units):
        f=col if isinstance(col,str) else col[i]; t=tc if isinstance(tc,str) else tc[i]
        ax.add_patch(FancyBboxPatch((x+i*w+gap/2,y),w-gap,h,boxstyle='round,pad=0,rounding_size=.45',fc=f,ec='none')); ax.text(x+i*w+w/2,y+h/2+.1,u,color=t,fontsize=fs,ha='center',va='center')
def protein(ax,x,y,h,scale,full,site=None,stop=None,label=None,fs=5.6):
    """a protein as a bar: full length, or up to the frameshift and on to the early stop, with the missing rest as an outline"""
    if site is None:
        ax.add_patch(Rectangle((x,y),full*scale,h,fc=KEEP,ec=FIN,lw=.5)); 
        if label: ax.text(x+full*scale/2,y+h/2+.1,label,fontsize=fs,ha='center',va='center')
        return
    ax.add_patch(Rectangle((x,y),full*scale,h,fc='none',ec='#BDBAC6',lw=.45,ls=(0,(2,1.6)))); ax.add_patch(Rectangle((x,y),site*scale,h,fc=KEEP,ec=FIN,lw=.5)); ax.add_patch(Rectangle((x+site*scale,y),max((stop-site)*scale,.45),h,fc=LOSTC,ec=MAG,lw=.5))
def bubbles(ax,x,y,hi=None,lim=(2.5,2.5),ticks=(0,3,10,30,100),key=(1,10,100,1000),col='#A9A3C9',keyloc=None,smax=60,ref=1000):
    """number of repeats at each pair of counts: area grows with the logarithm of the number; hi: (x, y, name, dx, dy, ha)"""
    f=lambda v:np.log10(np.asarray(v,float)+1); u,n=np.unique(np.stack([np.asarray(x,int),np.asarray(y,int)],1),axis=0,return_counts=True); size=lambda k:4.5+(smax-4.5)*np.log10(k)/np.log10(ref)
    ax.plot([-1,4],[-1,4],color='#9A9A9A',lw=.6,ls=(0,(4,3)),zorder=0); o=np.argsort(-n); ax.scatter(f(u[o,0]),f(u[o,1]),s=size(n[o]),color=col,lw=.35,edgecolor='white',zorder=1)
    for a,b,name,dx,dy,ha in hi or []: ax.scatter(f(a),f(b),s=26,color=MAG,edgecolor='white',lw=.5,zorder=4); ax.annotate(name,(f(a),f(b)),xytext=(dx,dy),textcoords='offset points',fontsize=6.5,ha=ha,va='center',color=ACC,zorder=5)
    ax.set_xlim(-.16,lim[0]); ax.set_ylim(-.16,lim[1])
    for w in 'xy': tk=[t for t in ticks if f(t)<=lim[0 if w=='x' else 1]]; getattr(ax,f'set_{w}ticks')(f(tk)); getattr(ax,f'set_{w}ticklabels')(tk)
    return [plt.Line2D([],[],ls='',marker='o',ms=np.sqrt(size(k)),mfc=col,mec='white',mew=.35,label=f'{k:,}') for k in key]
MEAS=[('y_arrays','STR loci'),('y_gc','G/C tracts'),('y_at','A/T tracts'),('y_24','2–4 bp units'),('y_all','All STRs'),('y_long','Long STR loci')]
def zdots(ax,get,rows,cols=MEAS,lim=6,sep=True):
    """effect divided by its standard error for each row and repeat measure: colour and size; dark ring, 5% false discovery rate. get(row, measure) -> (z, q) or None"""
    from matplotlib.colors import LinearSegmentedColormap,Normalize
    cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#F4F2F7','#A79FD3','#3B2F63']); nrm=Normalize(-lim,lim); rowbands(ax,len(rows)); xs=[j+(.35 if c[0]=='y_long' and sep else 0) for j,c in enumerate(cols)]
    for i,r in enumerate(rows):
        for x,(m,_) in zip(xs,cols):
            v=get(r,m)
            if v is None: ax.text(x,i,'–',ha='center',va='center',fontsize=6,color=GREY); continue
            ax.scatter(x,i,s=5+40*min(abs(v[0]),lim)/lim,color=cm(nrm(v[0])),edgecolor=INK if v[1]<.05 else '#BBB7C8',lw=.9 if v[1]<.05 else .3,zorder=2)
    if cols[-1][0]=='y_long' and sep: ax.axvline(len(cols)-1.32,color='#BBBBBB',lw=.5)
    ax.set_xlim(-.6,xs[-1]+.6); ax.set_ylim(len(rows)-.5,-.5); ax.xaxis.tick_top(); ax.set_xticks(xs,[c[1] for c in cols],rotation=40,ha='left',rotation_mode='anchor'); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]; return mpl.cm.ScalarMappable(nrm,cm)
def zkey(fig,box,sm,label='Effect / standard error'):
    c=fig.add_axes(box); cb=fig.colorbar(sm,cax=c,orientation='horizontal'); l=sm.norm.vmax; cb.set_ticks([-l,-l/2,0,l/2,l]); cb.ax.set_xticklabels([f'{t:g}'.replace('-','−') for t in (-l,-l/2,0,l/2,l)]); cb.outline.set_visible(False); c.tick_params(length=1.5); c.set_title(label,fontsize=6,pad=2); return c
