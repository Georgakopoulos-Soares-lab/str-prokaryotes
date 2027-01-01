# Supplementary Figure 19: other candidate genes
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'
# Supplementary figure: other genes linked to repeats
INS,HA,J3=pickle.load(open(SCR+'/three.pkl','rb')); IGd=pd.read_pickle(SCR+'/IGd.pkl'); RES=pd.read_pickle(SCR+'/RES.pkl'); nc=pd.read_pickle(SCR+'/nc.pkl'); SW_=pd.read_pickle(SCR+'/swtab.pkl'); AN=pickle.load(open(SCR+'/annot_out.pkl','rb'))
nf.style(); HH=196; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FAM='#3B2F63'; HUM='#8F86C9'; ARM='#E35D6A'; CT='#8A8A8A'; MET='#1F8A7D'
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
SRC={}
# a three signs
FM=[('four helix bundle protein','TIGR02436',FAM),('GxxExxY protein','GxxExxY',HUM),('endonuclease domain-containing protein','DUF559 endonuclease',ARM),('PDDEXK nuclease domain-containing protein','PDDEXK nuclease',CT),('virulence RhuM family protein','RhuM family',CT),('Uma2 family endonuclease','Uma2 endonuclease',CT)]; y=np.arange(7)[::-1]; r_=[]
for j,(t,cols) in enumerate((('Between neighbors\nin a relative (%)','ins'),('Hairpin arms (%)','hp'),('STR locus beside it (%)','ar'))):
    a=ax_(36+j*30,13,25,36)
    for i,(f,l,c) in enumerate(FM+[('all','Control genes','#444444')]):
        if cols=='ins': z=INS.loc['all genes of 300–420 bp' if f=='all' else f]; v=(z.share,z.lo,z.hi)
        else: z=HA.loc['control' if f=='all' else f]; v=(z[cols],z[cols+'lo'],z[cols+'hi'])
        nf.forest(a,[100*v[0]],[100*v[1]],[100*v[2]],[y[i]],c,'s' if f=='all' else 'o'); r_.append((l,cols,*map(float,v)))
    a.set_ylim(-.6,6.6); a.set_yticks(y,[l for _,l,_ in FM]+['Control genes'] if j==0 else []); a.tick_params(axis='y',length=0); a.set_title(t,loc='center',fontsize=6); a.set_xlim((-3,103) if j==0 else (-2,64) if j==1 else (-.4,11)); a.set_xticks([0,50,100] if j==0 else [0,30,60] if j==1 else [0,5,10])
SRC['a']=pd.DataFrame(r_,columns=['family','sign','share','low','high'])
# b joint model
b=ax_(143,13,33,36); k=0; J3=pd.read_pickle(SCR+'/joint_all_species.pkl'); yy=[]; lb=[]
for f,l,c in (('fh','TIGR02436',FAM),('gx','GxxExxY',HUM),('du','DUF559',ARM)):
    for s_,m in (('All species','o'),):
        for mo,fi in (('alone',False),('joint',True)):
            z=J3[(J3.family==f)&(J3.set==s_)&(J3.model==mo)].iloc[0]; nf.forest(b,[z.fold],[z.lo],[z.hi],[-k],c,m,fill=[fi]); k+=1
    yy.append(-(k-1.5)); lb.append(l); k+=.8
nf.logt(b,'x',[1,1.5,2]); b.set_xlim(.9,2.4); b.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(yy,lb); b.tick_params(axis='y',length=0); b.set_xlabel('Fold change in STR loci'); from matplotlib.lines import Line2D
b.legend([Line2D([],[],marker='o',ls='',mfc='white',mec='#555555',ms=3.2),Line2D([],[],marker='o',ls='',color='#555555',ms=3.2)],['alone','joint model'],loc='lower center',bbox_to_anchor=(.35,1.0),ncol=2,columnspacing=.6,handletextpad=.0); SRC['b']=J3
# c in-gene arrays
METAL={'CDF family Co(II)/Ni(II) efflux transporter DmeF':'Co/Ni efflux DmeF','nickel/cobalt transporter':'Ni/Co transporter','zinc ABC transporter substrate-binding protein':'Zn-binding protein (ABC)','urease accessory protein UreE':'Urease accessory UreE','hydrogenase nickel incorporation protein HypB':'Hydrogenase Ni insertion HypB','CobW family GTP-binding protein':'CobW family GTPase','metal ABC transporter solute-binding protein, Zn/Mn family':'Zn/Mn-binding protein (ABC)','nickel pincer cofactor biosynthesis protein LarC':'Ni pincer cofactor LarC'}
OTH={'FimV/HubP family polar landmark protein':'FimV/HubP, cell pole','ribonuclease E':'Ribonuclease E','cobaltochelatase subunit CobN':'Cobaltochelatase CobN','type I polyketide synthase':'Type I polyketide synthase','signal recognition particle-docking protein FtsY':'SRP receptor FtsY','two-partner secretion domain-containing protein':'Two-partner secretion','DNA polymerase III subunit gamma/tau':'DNA polymerase III γ/τ','autotransporter outer membrane beta-barrel domain-containing protein':'Autotransporter','chaperonin GroEL':'Chaperonin GroEL'}
q=IGd.loc[list(METAL)+list(OTH)].sort_values('per100'); c=ax_(48,68,40,62); ex=RES.groupby('prod').aa.agg(lambda x:x.value_counts().index[0] if len(x) else ''); rep=dict(zip(['CDF family Co(II)/Ni(II) efflux transporter DmeF','nickel/cobalt transporter','zinc ABC transporter substrate-binding protein','urease accessory protein UreE','hydrogenase nickel incorporation protein HypB','CobW family GTP-binding protein','metal ABC transporter solute-binding protein, Zn/Mn family','nickel pincer cofactor biosynthesis protein LarC','FimV/HubP family polar landmark protein','ribonuclease E','signal recognition particle-docking protein FtsY','two-partner secretion domain-containing protein','DNA polymerase III subunit gamma/tau','autotransporter outer membrane beta-barrel domain-containing protein','chaperonin GroEL'],['HG, HD','HS, HD','HD','HD','EH','HD','DH','HD','EP','AEV','AE','NPI, PT','EP, AP','PT','MGG']))
for i,(p,r) in enumerate(q.iterrows()): c.barh(i,r.per100,color=MET if p in METAL else '#C5C1D6',height=.68); c.text(r.per100+.25,i,rep.get(p,'mixed'),va='center',fontsize=5.4)
c.axvline(.1311,color='#444444',lw=.6,ls=(0,(3,2))); c.set_yticks(range(len(q)),[{**METAL,**OTH}[p] for p in q.index]); c.tick_params(axis='y',length=0); c.set_ylim(-.6,len(q)-.4); c.set_xlim(0,13.6); c.set_xticks([0,4,8,12]); c.set_xlabel('STR loci inside the gene per 100 copies'); c.barh([-9],[1],color=MET,label='nickel, cobalt or zinc'); c.barh([-9],[1],color='#C5C1D6',label='other'); c.legend(loc='lower right'); SRC['c']=q.reset_index()
# d unnamed clusters beside arrays
d=ax_(116,68,60,62); z=nc.sort_values('ratio').tail(16); lo=stats.chi2.ppf(.025,2*z.near)/2/z.exp; hi=stats.chi2.ppf(.975,2*z.near+2)/2/z.exp; nm=[]
for i,(k_,r) in enumerate(z.iterrows()):
    x=AN.get('cl|'+k_); nm.append((x[0][1] if x else 'no Pfam domain')+f' ({int(r.genera)})')
nf.forest(d,z.ratio.values,lo.values,hi.values,np.arange(len(z)),FAM); nf.logt(d,'x',[1,3,10,30]); d.set_xlim(.9,30); d.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); d.set_yticks(range(len(z)),nm); d.tick_params(axis='y',length=0); d.set_ylim(-.6,len(z)-.4); d.set_xlabel('Times beside an STR locus, observed / expected'); SRC['d']=z.assign(domain=nm).reset_index()
# e switched uncharacterized
e=ax_(48,148,124,40); G=SW_['row'].max()+1
for i in range(G):
    s_=SW_[SW_['row']==i]; e.plot([s_.units.min(),s_.units.max()],[i,i],color='#CFCFCF',lw=.7,zorder=1); on=s_.share_on>=.5; sz=6+34*np.sqrt(s_.strains/s_.strains.sum()); e.scatter(s_.units[on],np.full(on.sum(),i),s=sz[on],color=FAM,zorder=3,lw=0); e.scatter(s_.units[~on],np.full((~on).sum(),i),s=sz[~on],facecolor='white',edgecolor=ARM,lw=.9,zorder=3)
g=SW_.drop_duplicates('row').sort_values('row'); e.set_yticks(range(G),[f'$\\it{{{r.sp}}}$ ({r.unit})' for r in g.itertuples()]); e.tick_params(axis='y',length=0); e.set_ylim(G-.4,-.6); e.set_xlabel('Units in the repeat'); e.set_xlim(2,28.5); e.set_xticks([5,10,15,20]); e.scatter([],[],s=16,color=FAM,label='gene intact',lw=0); e.scatter([],[],s=16,facecolor='white',edgecolor=ARM,lw=.9,label='gene disrupted'); e.legend(loc='lower right',bbox_to_anchor=(1.0,1.0),ncol=2)
for i,r in enumerate(g.itertuples()): e.text(22,i,r.note,va='center',ha='left',fontsize=5.4,color='#5F5F5F')
SRC['e']=SW_
for l,x,y_ in (('a',2,5),('b',126,5),('c',2,63),('d',94,63),('e',2,143)): fig.text(x/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_19_candidate_genes')
