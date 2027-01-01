# Supplementary Figure 30: what public raw reads show about the recurrent changes
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
d=pickle.load(open(INP+'/results_from_reads.pkl','rb')); L,LS,PO,PT,R,T,G=[d[k] for k in ('L','LS','PO','PT','R','T','G')]; HH=178; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY
ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH]); GN=['mexB','pirA','mucA','mtrC','adeN','acrR','ompK36']; ORG=dict(mexB='P. aeruginosa',pirA='P. aeruginosa',mucA='P. aeruginosa',mtrC='N. gonorrhoeae',adeN='A. baumannii',acrR='K. pneumoniae',ompK36='K. pneumoniae')
# a: lineages with reads and lineages confirmed
a=ax_(20,11,62,42); y=np.arange(7); q=LS[LS.group=='changed'].set_index('gene').loc[GN]; nf.rowbands(a,7)
a.barh(y,q.lineages,height=.62,color='#E3E1EC',label='all lineages'); a.barh(y,q.with_five_or_more_reads,height=.62,color=ISO,label='with reads'); a.barh(y,q.confirmed,height=.26,color=FIN,label='change confirmed')
for i,r in enumerate(q.itertuples()): a.text(r.lineages+5,i,f'{r.confirmed} of {r.with_five_or_more_reads}',va='center',fontsize=6)
a.set_yticks(y,[it(g) for g in GN]); a.set_ylim(6.6,-.6); a.set_xlim(0,320); a.set_xticks([0,100,200]); a.tick_params(axis='y',length=0); a.set_xlabel('Lineages with the change'); a.legend(loc='lower left',bbox_to_anchor=(-.3,1.0),ncols=3,columnspacing=.9,handlelength=1.1)
# b: share of reads with the changed length
b=ax_(112,11,62,42); rng=np.random.default_rng(1); nf.rowbands(b,7)
def share(r):   # reads with a length other than the usual one
    c={int(x.split(': ')[0]):int(x.split(': ')[1]) for x in str(r.reads_by_length).split('; ') if ': ' in x}; return 100*(c.get(r.length_in_assembly_bp,0)/sum(c.values()) if r.group=='changed' else 1-c.get(r.length_in_assembly_bp,0)/sum(c.values()))
for g_,c_,m_,o_,l_ in (('changed',OR,'o',-.17,'isolates with the change'),('usual',GR,'s',.17,'isolates with the usual length')):
    q=L[(L.group==g_)&(L.reads_across>=5)]; v=np.array([share(r) for r in q.itertuples()]); yy=q.gene.map({g:i for i,g in enumerate(GN)}).values; b.plot(v,yy+o_+rng.uniform(-.11,.11,len(v)),m_,ms=2.1,color=c_,alpha=.6,mew=0,label=l_)
b.set_yticks(y,[it(g) for g in GN]); b.set_ylim(6.6,-.6); b.set_xlim(-3,103); b.tick_params(axis='y',length=0); b.set_xlabel('Reads that show the changed length (%)'); h,l=b.get_legend_handles_labels(); b.legend([Line2D([],[],ls='',marker=m,color=c,ms=3.4,mew=0) for m,c in (('o',OR),('s',GR))],l,loc='lower left',bbox_to_anchor=(-.1,1.0),ncols=2)
# c: meropenem resistance in isolates that have reads only
c=ax_(36,73,48,46); lab=[];k=0; CP=[('KPC','KPC'),('NDM','NDM'),('OXA-48-like','OXA-48-like'),('several','Several types'),('none','No carbapenemase')]; yt=[]
for i,(cp,nm) in enumerate(CP):
    for j,s in enumerate(('intact','lost')):
        yy=i*2.4+j; yt.append((yy,s)); 
        for u,cc,m,o in (('duplication',OR,'o',-.17),('no duplication',GR,'s',.17)):
            r=PT[(PT.Carbapenemase==cp)&(PT.OmpK35==s)&(PT.ompK36==u)].iloc[0]
            if r.Tested: c.plot([r.Lower_95,r.Upper_95],[yy+o]*2,color=cc,lw=.8); c.plot(r.Percent,yy+o,m,color=cc,ms=3.2)
            if r.Tested: c.text(104,yy+o*1.45,f'{int(r.Resistant)}/{int(r.Tested)}',fontsize=5.2,va='center',color=nf.ACC if cc==OR else '#5F5F5F')
    c.text(-48,i*2.4+.5,nm.replace('No carba','No\ncarba').replace('Several ','Several\n'),fontsize=6,va='center',ha='center')
c.set_yticks([v for v,_ in yt],[s for _,s in yt]); c.set_ylim(11.1,-.6); c.set_xlim(-3,102); c.tick_params(axis='y',length=0); c.set_xlabel('Isolates resistant to meropenem (%)'); c.legend([Line2D([],[],marker='o',color=OR,ms=3.2,lw=.8),Line2D([],[],marker='s',color=GR,ms=3.2,lw=.8)],[it('ompK36')+' duplication','no duplication'],loc='lower left',bbox_to_anchor=(.02,1.0),ncols=2); c.text(-13,-1.0,'OmpK35',fontsize=6,ha='center',va='center')
# d: odds ratios in both sets
e=ax_(120,73,54,46); q=PO[PO.Compared_within_the_same.str.contains('OmpK35')]; SN=[('Assemblies (Fig. 8c)','Assemblies\n(Fig. 8c)'),('Isolates with reads only','Reads only'),('Both sets together','Both')]; k=0; yl=[]
for i,(s,nm) in enumerate(SN):
    for dg,cc,m,o in (('meropenem',FIN,'o',-.16),('imipenem',ISO,'s',.16)):
        r=q[(q.Set==s)&(q.Drug==dg)].iloc[0]
        if np.isfinite(r.Odds_ratio) and r.Odds_ratio>0 and np.isfinite(r.Lower_95): nf.forest(e,[r.Odds_ratio],[r.Lower_95],[r.Upper_95],[i+o],cc,m,fill=[r.Lower_95>1 or r.Upper_95<1])
        else: e.text(1.15,i+o,'cannot be estimated',fontsize=5.6,va='center',color=cc)
e.set_yticks(range(3),[n for _,n in SN]); e.set_ylim(2.6,-.6); nf.logt(e,'x',[.01,.1,1,10,100]); e.set_xlim(.002,300); one(e); e.tick_params(axis='y',length=0); e.set_xlabel('Odds ratio for resistance with the duplication'); e.legend([Line2D([],[],marker='o',color=FIN,ms=3.2,lw=.8),Line2D([],[],marker='s',color=ISO,ms=3.2,lw=.8)],['meropenem','imipenem'],loc='lower left',bbox_to_anchor=(0,1.0),ncols=2)
# e: losses in chronic infection against other isolates
f=ax_(16,133,42,32); mx=max(R.losses_chronic.max(),5); lim=np.log10(mx+1)*1.12; hi=[(int(r.losses_other),int(r.losses_chronic),it(r.gene),6,-5 if r.gene=='mexB' else 2,'left') for r in T.itertuples()]; K_=nf.bubbles(f,R.losses_other,R.losses_chronic,hi,(max(1.1,np.log10(R.losses_other.max()+1)*1.25),lim),ticks=(0,1,3,10,30,100),smax=40); f.set_xlabel('Independent losses, other isolates'); f.set_ylabel('Independent losses,\nchronic lung infection'); f.legend(handles=K_,title='Repeats',title_fontsize=6,loc='upper left',bbox_to_anchor=(1.0,1.05),handletextpad=.1,alignment='left')
# f: the same repeats in assemblies and in reads
g=ax_(88,133,34,32); hi=[(int(r.losses_chronic_assemblies),int(r.losses_chronic),it(r.gene),5,1,'left') for r in R[R.position.isin([473785,1019499,832338])].itertuples()]; nf.bubbles(g,R.losses_chronic_assemblies,R.losses_chronic,hi,(3.15,lim),ticks=(0,1,3,10,30,100,300),smax=40); g.lines[0].set_visible(False); g.set_xlabel('Losses, assemblies\n(Fig. 7e)'); g.set_ylabel('Losses, reads only')
# g: share by source
w=ax_(148,133,28,32); SR=[('cystic fibrosis','Cystic fibrosis'),('bronchiectasis or COPD','Bronchiectasis,\nCOPD'),('other infections','Other infections'),('environment','Environment')]
for gn,cc,m,o in (('mucA',nf.ACC,'D',-.24),('pirA',OR,'o',0),('mexB',FIN,'s',.24)):
    q=G[G.gene==gn].set_index('source').loc[[s for s,_ in SR]]; nf.forest(w,100*q.share,100*q.low,100*q.high,np.arange(4)+o,cc,m,ms=2.8)
w.set_yticks(range(4),[n for _,n in SR]); w.set_ylim(3.6,-.6); w.tick_params(axis='y',length=0,pad=4); w.set_xscale('function',functions=(lambda x:np.sqrt(np.maximum(x,0)),lambda x:x**2)); w.set_xlim(0,60); w.set_xticks([0,1,5,20,50]); w.set_xticks([],minor=True); [l.set_clip_on(False) for l in w.lines]; w.set_xlabel('Isolates with the loss (%)'); w.legend([Line2D([],[],marker=m,color=c,ms=2.8,lw=.8) for m,c in (('D',nf.ACC),('o',OR),('s',FIN))],[it(x) for x in ('mucA','pirA','mexB')],loc='lower right',bbox_to_anchor=(1.08,1.0),ncols=3,columnspacing=.7,handletextpad=.3)
for l,x,y_ in (('a',2,5.5),('b',98,5.5),('c',2,68),('d',98,68),('e',2,128),('f',76,128),('g',126,128)): fig.text(x/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_30_reads')
