# Supplementary Figure 29: invasive disease in four species, the porin duplication over time, and the check against assembly errors
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
H=pickle.load(open(INP+'/clin/health.pkl','rb')); MM=nf.MM; WW,HH=180,122; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY; DOR='#B3364A'
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH])
# a observed against expected p-values, one panel per species
nm={'nm':'N. meningitidis','sp':'S. pneumoniae','sa':'S. aureus','hi':'H. influenzae'}
for i,k in enumerate(nm):
    a=ax_(15+i*42,13,34,34); s=H['site'][k]; p=np.sort(s['p'].dropna().values); n=len(p); x=-np.log10((np.arange(1,n+1)-.5)/n); a.scatter(x,-np.log10(p),s=4,color=FIN,lw=0); a.plot([0,4],[0,4],color=GR,lw=.6,ls=(0,(4,3)),zorder=0); th=-np.log10(.05/n); a.axhline(th,color=OR,lw=.6)
    a.set_xlim(-.1,3.2); a.set_ylim(-.15,4.3); a.set_xticks([0,1,2,3]); a.set_yticks([0,1,2,3,4]); a.set_title(f'{it(nm[k])}\n{H["site_n"][k][2]:,} genomes',fontsize=6.5,loc='center',pad=3)
    if i==0: nf.letter(a,'a',dx=-22,dy=14); a.set_ylabel('Observed −log$_{10}$ p'); a.text(3.1,th-.12,'5% after correction',fontsize=5.6,color=DOR,va='top',ha='right')
    else: a.set_yticklabels([])
fig.text((15+81)/WW,1-54/HH,'Expected −log$_{10}$ p',fontsize=7,ha='center',va='center')
# b duplication by year
b=ax_(17,72,56,36); nf.letter(b,'b',dx=-26); Y=H['year']
for e,col,mk in (('KPC',FIN,'o'),('OXA-48',OR,'^'),('NDM',ISO,'s')):
    t=Y[Y.enzyme==e]; b.fill_between(t.mid,100*t.low,100*t.high,color=col,alpha=.13,lw=0); b.plot(t.mid,100*t.share,mk+'-',color=col,ms=3,lw=.9,label={'OXA-48':'OXA-48-like'}.get(e,e))
b.set_xlim(2008,2026); b.set_xticks([2010,2015,2020,2025]); b.set_ylim(-3,88); b.set_xlabel('Year of collection (two-year bins)'); b.set_ylabel('$\\it{K.\\ pneumoniae}$ genomes with\nthe duplication (%)'); b.legend(loc='upper left',ncol=3)
# c changed repeats in finished and in draft genomes
c=ax_(112,72,56,36); nf.letter(c,'c',dx=-70); Q=H['qc']; y=np.arange(len(Q))
for k,col,mk,off,lab in (('fin',FIN,'o',-.15,'complete genomes'),('dra',ISO,'s',.15,'drafts')):
    c.hlines(y+off,100*Q[k+'_low'],100*Q[k+'_high'],color=col,lw=.8); c.plot(100*Q[k],y+off,mk,color=col,ms=3.2,label=lab)
c.set_yticks(y); c.set_yticklabels(Q.label); c.set_ylim(len(Q)-.5,-.6); c.set_xlim(-.6,32); c.set_xlabel('Genomes with a changed repeat (%)'); c.legend(loc='lower center',bbox_to_anchor=(.4,1.0),ncol=2); c.axhline(1.5,color='#CCCCCC',lw=.6)
finish(fig,'Supplementary_Figure_29_further_pathogens')
