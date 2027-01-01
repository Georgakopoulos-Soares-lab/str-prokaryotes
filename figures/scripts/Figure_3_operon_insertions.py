# Figure 3: gene families that mark insertions between operon genes
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
import os,sys,re,pickle,subprocess,collections,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon
N=INP+'/ncbi'
HT={'ins': ((0.9273, 0.8727, 0.9552), (0.1706, 0.121, 0.2045)), 'hp': ((0.519, 0.4425, 0.5687), (0.0148, 0.0098, 0.0201)), 'ar': ((0.0537, 0.0343, 0.0674), (0.0015, 0.0004, 0.0029)), 'ph': {'Bacteroidota': 52.18093699515347, 'Verrucomicrobiota': 34.84848484848485, 'Desulfobacterota': 0.0, 'Campylobacterota': 0.0, 'Pseudomonadota': 1.9830028328611897, 'Bacillota': 9.254992319508448, 'Cyanobacteriota': 25.806451612903224}}  # human-body values, see analysis/23
FH=N+'/fhb'; HB=N+'/hb'; P=FH+'/pdb'; nf.style(); MM=nf.MM; INK=nf.INK; FAM='#3B2F63'; HUM='#8F86C9'; CT='#8A8A8A'; ARM='#E35D6A'; ARM2='#F2B3B7'; H=160
F=pd.read_pickle(FH+'/F.pkl'); fig=plt.figure(figsize=(180*MM,H*MM))
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
def lab(l,x,y): fig.text(x/180,1-y/H,l,fontsize=8,fontweight='bold',va='center')
TX=nf.ACC; GEN='#D3CFE0'
# a an insertion, the empty site of a relative, the arms, and the ring formed by the protein
d=ax_(4,5,86,46); d.axis('off'); d.set_xlim(-190,690); d.set_ylim(-4.6,3.6); f=F[(F.asm=='GCF_021545845.1')&(F['lt']=='LRK53_RS01610')].iloc[0]; gu,gd,L=f.gu,f.gd,f.b-f.a
def gene(x0,x1,y,cl,l,it,op=False,tc='#222222'):
    h=.46; d.add_patch(Polygon([(x0,y-h),(x1,y-h),(x1,y+h),(x0,y+h)] if op else [(x0,y-h),(x1-20,y-h),(x1,y),(x1-20,y+h),(x0,y+h)],closed=True,fc=cl,ec='none',zorder=3)); d.text((x0+x1)/2-(0 if op else 6),y-.03,l,ha='center',va='center',color=tc,fontsize=6.5,style='italic' if it else 'normal',zorder=4)
y=.9; y2=-1.35; d.add_patch(Polygon([(0,y-.46),(gu+L+gd,y-.46),(8,y2+.46),(2,y2+.46)],closed=True,fc=ARM,alpha=.13,ec='none',zorder=0))
gene(-170,0,y,GEN,'accB',1); gene(gu,gu+L,y,FAM,'TIGR02436',0,tc='white'); gene(gu+L+gd,gu+L+gd+160,y,GEN,'accC',1,True); d.plot([0,gu+L+gd],[y,y],color=INK,lw=.7,zorder=1)
u0=gu-min(150,f.lu)+f.u0; u1=u0+f.u1-f.u0; v0=gu+L+f.v0; v1=gu+L+f.v1
for s,e in ((max(u0,0),u1),(v0,v1)): d.add_patch(Rectangle((s,y-.25),e-s,.5,fc=ARM,ec='none',zorder=5))
th=np.linspace(0,np.pi,60); mid,ra=((u0+u1)/2+(v0+v1)/2)/2,((v0+v1)/2-(u0+u1)/2)/2; d.plot(mid-ra*np.cos(th),y+.5+1.15*np.sin(th),color=ARM,lw=.9,zorder=2); d.text(mid,y+1.85,'arms pair over 27 bp',ha='center',va='bottom',fontsize=6,color=TX)
gene(-170,0,y2,GEN,'accB',1); gene(10,170,y2,GEN,'accC',1,True); d.text(185,y2,'Rhodanobacter denitrificans',va='center',fontsize=6,style='italic'); d.text(-170,2.2,'Rhodanobacter\nthiooxydans',va='center',fontsize=6,style='italic',linespacing=1.2)
d.plot([570,670],[y2-.25]*2,color=INK,lw=.8); d.text(620,y2-.1,'100 bp',ha='center',va='bottom',fontsize=6); d.text(-170,-2.85,'Arm before $\\it{accC}$: four copies of a 7 bp unit',fontsize=6,color=TX,va='center')
z=ax_(4,43.2,86,5); z.set_xlim(0,86); z.set_ylim(5,0); z.axis('off')
for i in range(4): nf.tiles(z,1.6+i*13.6,.4,13.6,3.9,['GAATCCC'],ARM if i%2==0 else '#EE9CA1',fs=5.4,tc='white' if i%2==0 else '#5A1620')
nf.tiles(z,57,.4,8,3.9,['ATG'],GEN,fs=5.4,tc='#222222'); z.text(66,2.4,'start of $\\it{accC}$',fontsize=5.8,va='center')
nf.picture(fig,[91/180,1-41/H,27/180,30/H],INP+'/struct/ring.png'); fig.text(104.5/180,1-7/H,'Family member,\nfive-copy ring',fontsize=6,ha='center',va='center',linespacing=1.1)
# b tests
e=ax_(143,12,33,34); T=[('Neighbors adjacent\nin a relative',(.9682,.951,.980),(.2874,.247,.321),HT['ins']),('Hairpin arms\naround the gene',(.5588,.5073,.6040),(.0243,.0182,.0299),HT['hp']),('STR locus\nin the gaps',(.0897,.0696,.1171),(.0070,.0050,.0097),HT['ar'])]
nf.rowbands(e,3)
for i,(l,x,k,hh) in enumerate(T):
    for v,cl,dy,mk,fi in ((x,FAM,-.3,'o',1),(hh[0],HUM,-.1,'o',1),(k,CT,.1,'s',1),(hh[1],CT,.3,'s',0)): e.plot([100*v[1],100*v[2]],[i+dy]*2,color=cl,lw=1.1); e.plot(100*v[0],i+dy,mk,ms=4.4 if mk=='o' else 3.8,color=cl,mfc=cl if fi else 'white',mec='white' if fi else cl,mew=.4 if fi else .8)
e.set_yticks(range(3)); e.set_yticklabels([t_[0] for t_ in T]); e.tick_params(axis='y',length=0); e.set_ylim(2.5,-.5); e.set_xlim(-3,103); e.set_xticks([0,25,50,75,100]); e.set_xlabel('Share of copies (%)')
for cl,mk,fi,l in ((FAM,'o',1,'Family, complete'),(HUM,'o',1,'Family, human body'),(CT,'s',1,'Control genes, complete'),(CT,'s',0,'Control genes, human body')): e.plot([],[],mk,ms=4,color=cl,mfc=cl if fi else 'white',mew=.7,ls='',label=l)
e.legend(loc='lower right',bbox_to_anchor=(1.05,1.0),ncol=2,fontsize=5.6,columnspacing=.8)
# c operons
Y2=65; o=ax_(22,Y2,29,34); S=[('cysD–cysN','sulfate adenylyltransferase subunit CysD','sulfate adenylyltransferase subunit CysN'),('sufC–sufD','Fe-S cluster assembly ATPase SufC','Fe-S cluster assembly protein SufD'),('groES–groEL','co-chaperone GroES','chaperonin GroEL'),('nuoC–nuoD','NADH-quinone oxidoreductase subunit C','NADH-quinone oxidoreductase subunit D'),('accB–accC','acetyl-CoA carboxylase biotin carboxyl carrier protein','acetyl-CoA carboxylase biotin carboxylase subunit'),('ruvC–hemW','crossover junction endodeoxyribonuclease RuvC','radical SAM family heme chaperone HemW'),('carA–carB','carbamoyl phosphate synthase small subunit','carbamoyl-phosphate synthase large subunit')]
ct=sorted([(n_,int(((F.pu==u)&(F['pd']==w)).sum()),F[(F.pu==u)&(F['pd']==w)]['gen'].nunique()) for n_,u,w in S],key=lambda r:-r[1])
nf.rowbands(o,7); o.hlines(range(7),0,[r[1] for r in ct],color=HUM,lw=2.2,zorder=2); o.plot([r[1] for r in ct],range(7),'o',ms=5,color=FAM,mec='white',mew=.5,zorder=3); o.set_yticks(range(7)); o.set_yticklabels([r[0] for r in ct],style='italic'); o.tick_params(axis='y',length=0); o.set_ylim(6.5,-.5); o.set_xlabel('Copies between the two genes'); o.set_xlim(0,222); o.set_xticks([0,50,100,150])
for i,r in enumerate(ct): o.text(r[1]+9,i,f'{r[2]} genera',va='center',fontsize=5.6,color='#5F5C6B')
# d arms of one insertion in eight Mesorhizobium species, one tile per copy of the unit
Mz=sorted([('M. huakuii',5.4,13.4),('sp. B2-1-8',2.9,8.6),('sp. RIZ17',5.1,9.0),('sp. M1B.F.Ca',12.1,4.4),('sp. 131-2-1',5.7,7.0),('sp. INR15',7.1,12.1),('sp. B4-1-4',6.0,8.7),('M. opportunistum',2.6,7.7)],key=lambda r:-(r[1]+r[2])); h=ax_(78,Y2,34,34)
for i,(l,u,v) in enumerate(Mz):
    for n_,sg,c1,c2 in ((u,-1,ARM,'#EE9CA1'),(v,1,ARM,'#EE9CA1')):
        for q in range(int(np.ceil(n_))): wd=min(1,n_-q); x0=sg*(.55+q); h.add_patch(Rectangle((x0 if sg>0 else x0-wd,i-.32),wd-.08,.64,fc=c1 if q%2==0 else c2,ec='none'))
h.spines['left'].set_visible(False); h.tick_params(axis='y',length=0); h.set_yticks(range(8)); h.set_yticklabels(['$\\it{M.}$ '+r[0] if r[0][:2]=='sp' else it(r[0]) for r in Mz]); h.set_xlim(-14.6,14.6); h.set_xticks([-10.55,-5.55,0,5.55,10.55]); h.set_xticklabels([10,5,0,5,10]); h.set_xlabel('Copies of the 7 bp unit'); h.set_ylim(7.5,-.5); h.text(-7.4,-1.0,'arm before',ha='center',fontsize=6,color=TX); h.text(7.4,-1.0,'arm after',ha='center',fontsize=6,color=TX)
# e all families: insertion between neighbors against hairpin arms
q=ax_(137,Y2,39,34); PT=pd.read_pickle(N+'/scr/layout.pkl'); NM4={'four helix bundle protein':('TIGR02436',FAM),'GxxExxY protein':('GxxExxY','#6A5FB0'),'endonuclease domain-containing protein':('DUF559',ARM),'DUF559 domain-containing protein':(None,ARM)}
o_=PT[~PT.mobile&~PT.index.isin(NM4)]; mo=PT[PT.mobile]; cm=LinearSegmentedColormap.from_list('l',['#ECEAF3','#A9A3C9','#5E5780']); hb=q.hexbin(100*o_.i_share_genus_mean,100*o_.hpg,gridsize=(38,27),extent=(-3,113,-2,82),bins='log',mincnt=1,cmap=cm,lw=0.15,edgecolors='white',zorder=1); q.scatter(100*mo.i_share_genus_mean,100*mo.hpg,s=9,marker='^',color=nf.GCc,lw=.25,edgecolor='white',zorder=3)
q.add_patch(Rectangle((75,20),36,59,fc=ARM,alpha=.09,ec='none',zorder=0))
for f_,(l,cl) in NM4.items():
    r=PT.loc[f_]; q.plot(100*r.i_share_genus_mean,100*r.hpg,'D',ms=4.8,color=cl,mec='white',mew=.5,zorder=5)
    if l: q.text(93,{'TIGR02436':74.5,'GxxExxY':68,'DUF559':61.5}[l],l,color=cl if cl!=ARM else TX,fontsize=6,va='center',ha='center')
q.set_xlim(-3,113); q.set_ylim(-2,82); q.set_xticks([0,25,50,75,100]); q.set_yticks([0,20,40,60,80]); q.set_xlabel('Copies between genes that are\nneighbors in a relative (%)'); q.set_ylabel('Hairpin arms (%)'); q.scatter([0],[77],s=9,marker='^',color=nf.GCc,lw=0); q.text(3.2,79,'transposase,\nintegrase',fontsize=5.6,va='top',linespacing=1.2)
ca=ax_(163,Y2-4.1,12,1.6); cb=fig.colorbar(hb,cax=ca,orientation='horizontal'); cb.outline.set_visible(False); cb.set_ticks([1,10,100,1000]); cb.set_ticklabels(['1','10','','1,000']); ca.xaxis.set_ticks_position('top'); ca.tick_params(length=1.2,width=.4,labelsize=5.2,pad=.8); ca.minorticks_off(); ca.text(-.08,.4,'other families',transform=ca.transAxes,ha='right',va='center',fontsize=6)
# f arm length between people
Y3=119; w=ax_(37,Y3,56,30); O=pd.read_pickle(HB+'/O.pkl'); V=pd.read_pickle(HB+'/V.pkl'); A4=pd.read_pickle(HB+'/arms_target.pkl'); pk=[('Odoribacter splanchnicus','O. splanchnicus'),('CAG-110 sp900540635','CAG-110 sp900540635'),('Prevotella sp900557255','Prevotella sp900557255'),('Bacteroides stercoris','B. stercoris'),('Akkermansia muciniphila_B','A. muciniphila B')]; A5=A4[(A4.side=='dn')&A4.full].copy(); A5['units']=(A5.ln//A5.unit.str.len()).astype(int)
nf.rowbands(w,5); sz=lambda s: 6+110*s
for i,(s,l) in enumerate(pk):
    v=A5[A5.sp==s].units.value_counts().sort_index(); n=v.sum(); w.plot([v.index.min(),v.index.max()],[i,i],color='#D5D1E0',lw=1.2,zorder=1); w.scatter(v.index,[i]*len(v),s=sz(v/n),color=ARM,lw=.5,edgecolor='white',zorder=3); w.text(14.9,i,f'n = {n}',va='center',fontsize=5.8,color='#5F5C6B')
w.set_yticks(range(5)); w.set_yticklabels([l for _,l in pk],style='italic'); w.tick_params(axis='y',length=0); w.set_ylim(4.5,-.5); w.set_xlim(1.2,17.4); w.set_xticks([2,4,6,8,10,12,14]); w.set_xlabel('Copies of the unit in the arm after the gene')
w.legend(handles=[Line2D([],[],ls='',marker='o',ms=np.sqrt(sz(k)),mfc=ARM,mec='white',mew=.5,label=f'{100*k:.0f}%') for k in (.1,.5,.9)],loc='lower left',bbox_to_anchor=(-.02,1.0),ncol=4,title=None,handletextpad=.5,columnspacing=1.2); w.text(11.4,-.93,'share of genomes',fontsize=6,va='center')
# g sites with and without the insertion
g=ax_(141,Y3,35,30); O2=O[O['empty']>=5].copy(); O2['f']=O2.filled/(O2.filled+O2['empty']); O2=O2.sort_values('f'); nm={'Prevotella sp900557255':'Prevotella sp900557255','Prevotella sp900552675':'Prevotella sp900552675','Bacteroides faecis':'B. faecis','CAG-110 sp900540635':'CAG-110 sp900540635'}
x_=100*O2.f; g.barh(range(len(O2)),x_-.6,color=FAM,height=.56); g.barh(range(len(O2)),100-x_-.6,left=x_+.6,color='#D9D6E2',height=.56); g.set_yticks(range(len(O2))); g.set_yticklabels([nm.get(s,s) for s in O2.sp],style='italic'); g.tick_params(axis='y',length=0); g.set_xlim(0,100); g.set_xticks([0,25,50,75,100]); g.set_xlabel('Genomes with the site resolved (%)')
for i,r in enumerate(O2.itertuples()): g.text(3,i,str(r.filled),va='center',color='white',fontsize=6); g.text(97,i,str(r.empty),va='center',ha='right',fontsize=6)
g.text(0,len(O2)-.42,'inserted',color=FAM,fontsize=6,va='bottom'); g.text(100,len(O2)-.42,'not inserted',color='#6B6B6B',fontsize=6,va='bottom',ha='right'); g.set_ylim(-.55,len(O2)-.45)
for l,x,y0 in (('a',2,4),('b',120,4),('c',2,Y2-6),('d',57,Y2-6),('e',120,Y2-6),('f',2,Y3-6),('g',107,Y3-6)): lab(l,x,y0)
finish(fig,'Figure_3_operon_insertions')
