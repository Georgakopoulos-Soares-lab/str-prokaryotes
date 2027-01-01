# Figures, Source Data and Supplementary Data of the trait and lineage analyses (Fig. 1a-c, Supplementary Figs. 1 to 6)
# Analysis steps in the order they were run. Paths start at the work folder named in STR_WORK.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Build the order-level tree for the introductory figure
def parse_newick(t):
    # iterative parser: returns parent, length, label arrays
    par=[-1];ln=[0.];lab=['']; cur=0; i=0; n=len(t); new=True
    tok=re.compile(r"[(),;]|'[^']*'|:[^(),;]*|[^(),:;']+")
    par=[-1]; node=0; last=0
    for m in tok.finditer(t):
        x=m.group()
        if x=='(':
            par.append(node); ln.append(0.); lab.append(''); node=len(par)-1; last=node
        elif x==',':
            p=par[last]; par.append(p); ln.append(0.); lab.append(''); node=len(par)-1; last=node
        elif x==')':
            last=par[last]; node=last
        elif x==';': break
        elif x[0]==':': ln[last]=float(x[1:])
        else: lab[last]=x.strip("'")
    return np.array(par),np.array(ln),lab
# root node 0 is opened by first '('; children appended under it
def prune(par,ln,lab,keep):
    n=len(par); ch=np.zeros(n,int); kids=[[] for _ in range(n)]
    idx={l:i for i,l in enumerate(lab) if l in keep}; use=np.zeros(n,bool)
    for i in idx.values():
        j=i
        while j>=0 and not use[j]: use[j]=True; j=par[j]
    for i in range(1,n):
        if use[i]: kids[par[i]].append(i)
    def build(i,d):  # collapse single-child nodes, iterative
        while len(kids[i])==1: i=kids[i][0]; d+=ln[i]
        return i,d
    out={}; st=[build(0,0.)]; root=st[0][0]; T={root:(None,0.)}; C={}
    while st:
        i,d=st.pop(); C[i]=[]
        for k in kids[i]: j,e=build(k,ln[k]); T[j]=(i,e); C[i].append(j); st.append((j,e))
    return root,T,C
al=AL.copy(); al['oid']=al.domain+'|'+al.order.astype(str); X=np.column_stack([np.ones(len(al)),np.log2(al.bp),al.gcf,al.gcf**2]+[(al.layer==l).astype(float) for l in al.layer.unique()[1:]]); b=np.linalg.lstsq(X,al.y_arr.astype(float),rcond=None)[0]; al['e']=al.y_arr.astype(float)-X@b
o=al.groupby('oid').agg(dom=('domain','first'),ph=('phylum','first'),order=('order','first'),n=('e','size'),e=('e','mean'),med=('arr','median'),**{l:('layer',lambda x,l=l:(x==l).sum()) for l in al.layer.unique()}); print(len(o),al.layer.unique()); k=o[o.n>=30]; print(len(k),k.n.sum()/len(al),k.groupby('dom').size()); print(k.e.describe())
rep=al.sort_values('layer').drop_duplicates('oid').set_index('oid').tip; k=k.assign(tip=rep.reindex(k.index))
TR={}
for d_,f in (('Bacteria','bac.tree'),('Archaea','ar.tree')):
    p_,l_,b_=parse_newick(open(N+'/'+f).read()); s_=set(k[k.dom==d_].tip); print(d_,len(p_),len(s_&set(b_)),len(s_)); TR[d_]=prune(p_,l_,b_,s_)+(b_,)
pickle.dump((k,{d_:(r_,T_,C_,{i:TR[d_][3][i] for i in T_}) for d_,(r_,T_,C_,_) in TR.items()}),open(N+'/scr/tree.pkl','wb')); print(k.sort_values('e')[['order','n','e','med']].iloc[[0,1,2,-3,-2,-1]])

# ---- Load the calibration data for the combined supplementary figure
D={s:SDX.parse(s) for s in ('Fig1b','Fig1c','Fig1d','SFig1a','SFig1b','SFig1c')}
for s in ('Fig1c','SFig1a','SFig1b','SFig1c'): print(s,D[s].head(4).to_string())
print(D['SFig1c'].cls.unique(),D['SFig1c'].period.unique())
print(open(REPO+'/figures/supplementary_figure_1.py').read()[:3800])

# ---- Draw the supplementary figure on other candidate genes
print(sh(f'date; cat {HB}/reads.log {HB}/reads2.log | wc -l'))
code_se=r'''
# Supplementary figure: other genes linked to repeats
INS,HA,J3=pickle.load(open(SCR+'/three.pkl','rb')); IGd=pd.read_pickle(SCR+'/IGd.pkl'); RES=pd.read_pickle(SCR+'/RES.pkl'); nc=pd.read_pickle(SCR+'/nc.pkl'); SW_=pd.read_pickle(SCR+'/swtab.pkl'); AN=pickle.load(open(SCR+'/annot_out.pkl','rb'))
nf.style(); HH=196; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FAM='#0B3C6F'; HUM='#3B9AD1'; ARM='#D9731A'; CT='#8A8A8A'; MET='#2A8C82'
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
SRC={}
# a three signs
FM=[('four helix bundle protein','TIGR02436',FAM),('GxxExxY protein','GxxExxY',HUM),('endonuclease domain-containing protein','DUF559 endonuclease',ARM),('PDDEXK nuclease domain-containing protein','PDDEXK nuclease',CT),('virulence RhuM family protein','RhuM family',CT),('Uma2 family endonuclease','Uma2 endonuclease',CT)]; y=np.arange(7)[::-1]; r_=[]
for j,(t,cols) in enumerate((('Between neighbors\nin a relative (%)','ins'),('Hairpin arms (%)','hp'),('Array beside it (%)','ar'))):
    a=ax_(36+j*30,13,25,36)
    for i,(f,l,c) in enumerate(FM+[('all','Control genes','#444444')]):
        if cols=='ins': z=INS.loc['all genes of 300–420 bp' if f=='all' else f]; v=(z.share,z.lo,z.hi)
        else: z=HA.loc['control' if f=='all' else f]; v=(z[cols],z[cols+'lo'],z[cols+'hi'])
        nf.forest(a,[100*v[0]],[100*v[1]],[100*v[2]],[y[i]],c,'s' if f=='all' else 'o'); r_.append((l,cols,*map(float,v)))
    a.set_ylim(-.6,6.6); a.set_yticks(y,[l for _,l,_ in FM]+['Control genes'] if j==0 else []); a.tick_params(axis='y',length=0); a.set_title(t,loc='center',fontsize=6); a.set_xlim((-3,103) if j==0 else (-2,64) if j==1 else (-.4,11)); a.set_xticks([0,50,100] if j==0 else [0,30,60] if j==1 else [0,5,10])
SRC['a']=pd.DataFrame(r_,columns=['family','sign','share','low','high'])
# b joint model
b=ax_(143,13,33,36); k=0; yy=[]; lb=[]
for f,l,c in (('fh','TIGR02436',FAM),('gx','GxxExxY',HUM),('du','DUF559',ARM)):
    for s_,m in (('Finished genomes','o'),('New species','s')):
        for mo,fi in (('alone',False),('joint',True)):
            z=J3[(J3.family==f)&(J3.set==s_)&(J3.model==mo)].iloc[0]; nf.forest(b,[z.fold],[z.lo],[z.hi],[-k],c,m,fill=[fi]); k+=1
    yy.append(-(k-2.5)); lb.append(l); k+=.8
nf.logt(b,'x',[1,1.5,2]); b.set_xlim(.9,2.4); b.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(yy,lb); b.tick_params(axis='y',length=0); b.set_xlabel('Fold change in STR arrays'); from matplotlib.lines import Line2D
b.legend([Line2D([],[],marker='o',ls='',color='#555555',ms=3.2),Line2D([],[],marker='s',ls='',color='#555555',ms=3.2),Line2D([],[],marker='o',ls='',mfc='white',mec='#555555',ms=3.2)],['finished','new species','alone (open)'],loc='lower center',bbox_to_anchor=(.35,1.0),ncol=3,columnspacing=.6,handletextpad=.0); SRC['b']=J3
# c in-gene arrays
METAL={'CDF family Co(II)/Ni(II) efflux transporter DmeF':'Co/Ni efflux DmeF','nickel/cobalt transporter':'Ni/Co transporter','zinc ABC transporter substrate-binding protein':'Zn-binding protein (ABC)','urease accessory protein UreE':'Urease accessory UreE','hydrogenase nickel incorporation protein HypB':'Hydrogenase Ni insertion HypB','CobW family GTP-binding protein':'CobW family GTPase','metal ABC transporter solute-binding protein, Zn/Mn family':'Zn/Mn-binding protein (ABC)','nickel pincer cofactor biosynthesis protein LarC':'Ni pincer cofactor LarC'}
OTH={'FimV/HubP family polar landmark protein':'FimV/HubP, cell pole','ribonuclease E':'Ribonuclease E','cobaltochelatase subunit CobN':'Cobaltochelatase CobN','type I polyketide synthase':'Type I polyketide synthase','signal recognition particle-docking protein FtsY':'SRP receptor FtsY','two-partner secretion domain-containing protein':'Two-partner secretion','DNA polymerase III subunit gamma/tau':'DNA polymerase III γ/τ','autotransporter outer membrane beta-barrel domain-containing protein':'Autotransporter','chaperonin GroEL':'Chaperonin GroEL'}
q=IGd.loc[list(METAL)+list(OTH)].sort_values('per100'); c=ax_(48,68,40,62); ex=RES.groupby('prod').aa.agg(lambda x:x.value_counts().index[0] if len(x) else ''); rep=dict(zip(['CDF family Co(II)/Ni(II) efflux transporter DmeF','nickel/cobalt transporter','zinc ABC transporter substrate-binding protein','urease accessory protein UreE','hydrogenase nickel incorporation protein HypB','CobW family GTP-binding protein','metal ABC transporter solute-binding protein, Zn/Mn family','nickel pincer cofactor biosynthesis protein LarC','FimV/HubP family polar landmark protein','ribonuclease E','signal recognition particle-docking protein FtsY','two-partner secretion domain-containing protein','DNA polymerase III subunit gamma/tau','autotransporter outer membrane beta-barrel domain-containing protein','chaperonin GroEL'],['HG, HD','HS, HD','HD','HD','EH','HD','DH','HD','EP','AEV','AE','NPI, PT','EP, AP','PT','MGG']))
for i,(p,r) in enumerate(q.iterrows()): c.barh(i,r.per100,color=MET if p in METAL else '#B8C4D0',height=.68); c.text(r.per100+.25,i,rep.get(p,'mixed'),va='center',fontsize=5.4)
c.axvline(.1311,color='#444444',lw=.6,ls=(0,(3,2))); c.set_yticks(range(len(q)),[{**METAL,**OTH}[p] for p in q.index]); c.tick_params(axis='y',length=0); c.set_ylim(-.6,len(q)-.4); c.set_xlim(0,13.6); c.set_xlabel('Arrays inside the gene per 100 copies'); c.barh([-9],[1],color=MET,label='nickel, cobalt or zinc'); c.barh([-9],[1],color='#B8C4D0',label='other'); c.legend(loc='lower right'); SRC['c']=q.reset_index()
# d unnamed clusters beside arrays
d=ax_(116,68,60,62); z=nc.sort_values('ratio').tail(16); lo=stats.chi2.ppf(.025,2*z.near)/2/z.exp; hi=stats.chi2.ppf(.975,2*z.near+2)/2/z.exp; nm=[]
for i,(k_,r) in enumerate(z.iterrows()):
    x=AN.get('cl|'+k_); nm.append((x[0][1] if x else 'no Pfam domain')+f' ({int(r.genera)})')
nf.forest(d,z.ratio.values,lo.values,hi.values,np.arange(len(z)),FAM); nf.logt(d,'x',[1,3,10,30]); d.set_xlim(.9,30); d.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); d.set_yticks(range(len(z)),nm); d.tick_params(axis='y',length=0); d.set_ylim(-.6,len(z)-.4); d.set_xlabel('Times beside an array, observed / expected'); SRC['d']=z.assign(domain=nm).reset_index()
# e switched uncharacterized
e=ax_(48,148,124,40); G=SW_['row'].max()+1
for i in range(G):
    s_=SW_[SW_['row']==i]; e.plot([s_.units.min(),s_.units.max()],[i,i],color='#CFCFCF',lw=.7,zorder=1); on=s_.share_on>=.5; sz=6+34*np.sqrt(s_.strains/s_.strains.sum()); e.scatter(s_.units[on],np.full(on.sum(),i),s=sz[on],color=FAM,zorder=3,lw=0); e.scatter(s_.units[~on],np.full((~on).sum(),i),s=sz[~on],facecolor='white',edgecolor=ARM,lw=.9,zorder=3)
g=SW_.drop_duplicates('row').sort_values('row'); e.set_yticks(range(G),[f'$\\it{{{r.sp}}}$ ({r.unit})' for r in g.itertuples()]); e.tick_params(axis='y',length=0); e.set_ylim(G-.4,-.6); e.set_xlabel('Units in the repeat'); e.set_xlim(2,23); e.scatter([],[],s=16,color=FAM,label='gene intact',lw=0); e.scatter([],[],s=16,facecolor='white',edgecolor=ARM,lw=.9,label='gene disrupted'); e.legend(loc='lower right',bbox_to_anchor=(1.0,1.0),ncol=2)
for i,r in enumerate(g.itertuples()): e.text(22.9,i,r.note,va='center',ha='right',fontsize=5.4,color='#5F5F5F')
SRC['e']=SW_
for l,x,y_ in (('a',2,5),('b',126,5),('c',2,63),('d',94,63),('e',2,143)): fig.text(x/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
'''
t=sq.sort_values(['distinct_lengths','strains_with_locus'],ascending=False).head(11).reset_index(drop=True); rows=[]
for i,r in t.iterrows():
    a_=pickle.load(open(f"{N}/case/an_{r.species.replace(' ','_')}.pk",'rb')); u=a_['U']; u=u[u.key==int(r.locus,16)]; on=(u.ins&(u.ps==0)).values; x=pd.DataFrame({'v':u.val.values,'on':on}).groupby('v').on.agg(['size','mean']); k='sw|'+r.species.split()[0][0]+'. '+r.species.split()[1]+'|'+r.locus; an=AN_.get(k); note=f"{len(r.seq)} residues, "+(an[0][1] if an else 'no Pfam domain')
    rows+=[(i,r.species.split()[0][0]+'. '+r.species.split()[1],r.unit,r.protein,note,int(v_),int(s_),m__) for v_,s_,m__ in zip(x.index,x['size'],x['mean'])]
SW_=pd.DataFrame(rows,columns='row sp unit protein note units strains share_on'.split()); SW_['sp']=SW_.sp.str.replace(' ',r'\ '); SW_.to_pickle(SCR+'/swtab.pkl')
open(N+'/src/sfig_candidates.py','w').write(code_se); fig,ns=drawfig(code_se,stats=stats); fig.savefig(W0+'/.cache/fig/se.png',dpi=150); print(render_check(fig,final_width_in=7.09,min_pt=5)); plt.close(fig)

# ---- Collect the facts for the supplementary note
m2=pd.read_pickle(SCR+'/mem.pkl'); m2['order']=m2.asm.map(go_); phm=pd.concat([meta.phylum.astype(str),AL.loc[~AL.index.isin(meta.index),'phylum'].astype(str)]); phm=phm[~phm.index.duplicated()]; m2['ph']=m2.asm.map(phm)
x=m2[m2.fam.isin(['~'+i for i in nc.index])]; print(x.groupby('fam').ph.agg(lambda s:s.value_counts(normalize=True).head(1).to_dict()).to_string()); print('Pfam',sum(('cl|'+i) in AN_ for i in nc.index),len(nc),nc.ratio.min(),nc.ratio.max()); x3=m2[m2.near&m2.fam.isin(['~'+i for i in nc.index])]; print('near copies phylum',x3.ph.value_counts().head(4).to_dict())
for u in ('GCF_004349355.1|','GCF_002846575.1|','GCF_035156415.1|'):
    f=[i for i in m2.fam.unique() if i.startswith('~'+u)][0]; y_=m2[m2.fam==f]; print(u,len(y_),y_.genus.nunique(),y_.ph.value_counts().head(3).to_dict(),(y_.sc>=30).mean().round(2),UI.loc[f].to_dict())
p42=C1[C1.pn_passes==True].sort_values('pn_effect_finished'); print([(n,round(2**a,2),round(2**b,2)) for n,a,b in zip(p42.index,p42.pn_effect_finished,p42.pn_effect_new)])
u_=PN[PN.passes==True].index.tolist(); fu=pd.read_excel(sd+'Supplementary_Data_12_presence_absence.xlsx',sheet_name='Families_units'); print(fu[fu.passes==True][['family','effect_finished','effect_new']]); print(ES.groupby('name').inserted.describe().round(0)); print('RAYT row',pt.loc['REP-associated tyrosine transposase'].to_dict())

# ---- Save the calibration and human-body figures

# Shows: Supplementary_Figure_1_calibration: six panels on the genomes in the panel, recovery of repeats in drafts and expected counts. Isolate drafts recover arrays at 0.99 times the density of finished genomes.
# Methods: Supplementary_Figure_1_calibration.png, Supplementary_Figure_1_calibration.pdf
# 1. Compared drafts and finished genomes of the same species.
# 2. Ratios are Mantel-Haenszel estimates; intervals resample species.
fig,ns1=drawfig(code_s1); p=FG+STEM['calib']; fig.savefig(p+'.pdf'); fig.savefig(p+'.png',dpi=600); plt.close(fig)
th=open(N+'/src/sfig_human.py').read(); th=th.replace(',TXT,',','+repr(TXT)+','); open(N+'/src/sfig_human.py','w').write(th); nh={}; exec(th,nh)
# Shows: Supplementary_Figure_11_human_body: seven panels on TIGR02436 in human-body genomes, metagenomes and raw reads. All 25 tests with reads across both flanks agree with the assembly.
# Changed: panels with raw reads and with phyla added
# Methods: Supplementary_Figure_11_human_body.png, Supplementary_Figure_11_human_body.pdf
# 1. Shares of species with the gene by body site and phylum, with Wilson intervals; copies per genome in assembled metagenomes.
# 2. Read raw Illumina data of 13 gut samples and measured the distance between two exact 15 bp flanks in each read.
# 3. Compared the commonest distance with the distance in the assembled genome.
fh=nh['fig']; print(render_check(fh,final_width_in=7.09,min_pt=5)); p=FG+STEM['human']; fh.savefig(p+'.pdf'); fh.savefig(p+'.png',dpi=600); plt.close('all'); print(nh['SRC8'].keys() if 'SRC8' in nh else 0, th[-1500:-700])

# ---- Fix the figure height and look at the source tables

th=open(N+'/src/sfig_human.py').read().replace('172*MM','178*MM').replace('H=172','H=178'); open(N+'/src/sfig_human.py','w').write(th); nh={}; exec(th,nh)
# Shows: Supplementary_Figure_11_human_body: seven panels on TIGR02436 in human-body genomes, metagenomes and raw reads. All 25 tests with reads across both flanks agree with the assembly.
# Changed: taller page, so that the lowest axis label is not cut
# Methods: Supplementary_Figure_11_human_body.png, Supplementary_Figure_11_human_body.pdf
# 1. Shares of species with the gene by body site and phylum, with Wilson intervals; copies per genome in assembled metagenomes.
# 2. Read raw Illumina data of 13 gut samples and measured the distance between two exact 15 bp flanks in each read.
# 3. Compared the commonest distance with the distance in the assembled genome.
fh=nh['fig']; print(render_check(fh,final_width_in=7.09,min_pt=5)); p=FG+STEM['human']; fh.savefig(p+'.pdf'); fh.savefig(p+'.png',dpi=600); plt.close('all')
s=open(MS+'/si_new.py').read(); s=rp(s,'for each family alone and for the three together in one phylogenetic regression, with 95% intervals.','for each family alone (open marks) and for the three together in one phylogenetic regression (filled marks), with 95% intervals. Circles, finished genomes; squares, new species.'); open(MS+'/si_new.py','w').write(s)
print([l.strip()[:150] for l in code_s1.split('\n') if "D['" in l]); 
def shape(x): return x.shape if hasattr(x,'shape') else type(x)
import pickle
S4=pickle.load(open(SCR+'/src4.pkl','rb')); print({k:(shape(v),list(getattr(v,'columns',[]))[:8]) for k,v in S4.items()})
S5=pickle.load(open(SCR+'/fig5in.pkl','rb')); print({k:(shape(v),list(getattr(v,'columns',[]))[:8]) for k,v in S5.items()} if isinstance(S5,dict) else type(S5)); TR=pickle.load(open(SCR+'/tree.pkl','rb')); print(type(TR), {k:shape(v) for k,v in TR.items()} if isinstance(TR,dict) else [shape(z) for z in TR] if isinstance(TR,(tuple,list)) else TR.head()); print(open(N+'/src/fig1_overview.py').read()[:1500]); D0=pd.read_excel(STR_WORK+'/results/ncomms/Source_Data.xlsx',sheet_name='Contents'); print(D0.to_string()[:6000])

# ---- Renumber the Source Data workbook and add the new panels

SDX=STR_WORK+'/results/ncomms/Source_Data.xlsx'; bak=W0+'/.cache/Source_Data_prev.xlsx'
if not os.path.exists(bak): shutil.copy(SDX,bak)
S0=pd.read_excel(bak,sheet_name=None); desc={r.iloc[0]:r.iloc[1] for _,r in S0['Contents'].iterrows()}
mp={'SFig1a':'Fig1b','SFig1b':'Fig1c','SFig1c':'Fig1d','SFig1d':'SFig1a','SFig1e':'SFig1b','SFig1f':'SFig1c'}
mp.update({f'Fig2{x}':f'Fig2{x}' for x in 'abcd'}); mp.update({f'Fig3{x}':f'Fig9{x}' for x in 'abcde'}); mp.update({'Fig4c':'Fig5c','Fig4e':'Fig5e','Fig4f':'Fig5f','Fig4g':'Fig5g','Fig4j':'Fig5j','Fig5a':'Fig6a','Fig5b':'Fig6b','Fig5c':'Fig6d','Fig5d':'Fig6c','Fig5e':'Fig6e'}); mp.update({f'Fig6{x}':f'Fig8{x}' for x in 'abcd'})
no=lambda k: sn.index(k)+1
for k,pre in (('repl','SFig2'),('excess','SFig3'),('orders','SFig4'),('families','Fig4'),('maint','SFig7'),('units','Fig3'),('strains','SFig5'),('plasmids','SFig6'),('human','SFig8'),('growth','SFig9'),('reads','SFig12'),('origin','Fig7'),('kegg','SFig11'),('pathways','SFig10'),('repair','Fig10'),('evol','SFig13')):
    for s in S0:
        m=re.fullmatch(pre+r'([a-g]*)',s)
        if m: mp[f'SFig{no(k)}{m[1]}']=s
NEW={v:None for v in ()}; T=[(n_,S0[o_],desc[o_]) for n_,o_ in mp.items()]
unused=set(S0)-set(mp.values())-{'Contents'}; print('unused',unused)
ORD_=TR[0].reset_index(); 
E1_=S5[2].assign(set='all repeats').rename(columns={'cls':'group'}); E2_=S5[3].assign(set='by variation').rename(columns={'grp':'group','var':'varies'}); E12=pd.concat([E1_,E2_]).rename(columns={'exp':'expected_from_all_residues'})
code5=c5; SXn=[('HELPY','O26006'),('NEIG1','Q5F8W9'),('HAEIN','P44836'),('NEIG1','Q5F602'),('PSEAE','Q9I447')]; rg=RA[RA.acc.isin([a for _,a in SXn])][['acc','sp','product','unit','c','r0','r1','plmean']].rename(columns={'c':'copies','r0':'first_residue','r1':'last_residue','plmean':'mean_confidence'})
lay=S4['layout']; print(lay.columns.tolist())
T+=[('Fig1c',ORD_,'Orders in the tree: species per layer and mean array number relative to expectation'),('Fig4h',lay[['family','i_copies','i_genera']+[c for c in lay.columns if c in('i_share','i_share_genus_mean','share_with_arms','copies','genera')]] if 'family' in lay else lay,'All named families: share inserted between neighbors and share with hairpin arms'),('Fig4i',S4['people'],'Unit copies in complete arms in genomes from different gut samples'),('Fig5f',E12,'Share of repeats that encode flexible regions'),('Fig5g',rg,'Repeats in the five proteins shown')]
K=no('elements'); H_=no('human'); SW2=SRC_E['e'].drop(columns='row').assign(sp=lambda x:x.sp.str.replace('\\','',regex=False))
T+=[(f'SFig{K}a',SRC_E['a'],'Three signs in six families and control genes'),(f'SFig{K}b',SRC_E['b'],'Effect of each family on array number, alone and jointly'),(f'SFig{K}c',SRC_E['c'],'Arrays inside genes by family'),(f'SFig{K}d',SRC_E['d'],'Unnamed protein clusters beside arrays'),(f'SFig{K}e',SW2,'Unit number and gene state in uncharacterized switched genes'),(f'SFig{H_}f',nh['SRC8']['reads'],'Distances between flanks in raw reads and assemblies'),(f'SFig{H_}g',nh['SRC8']['phyla'],'Species with the gene by phylum')]
kf=lambda s:(s.startswith('S'),int(re.search(r'\d+',s)[0]),s); T.sort(key=lambda x:kf(x[0])); assert len({t[0] for t in T})==len(T)
from openpyxl.styles import Font
def write(path,title,T,head='Sheet'):
    with pd.ExcelWriter(path,engine='openpyxl') as w:
        ct=pd.DataFrame([(a,c,len(b)) for a,b,c in T],columns=[head,'Contents','Rows']); ct.to_excel(w,sheet_name='Contents',index=False,startrow=2); w.sheets['Contents']['A1']=title
        for a,b,c in T: b.to_excel(w,sheet_name=a,index=False)
        for ws in w.book.worksheets:
            for r in ws.iter_rows(min_row=1,max_row=1):
                for z in r: z.font=Font(bold=True)
            for col in ws.iter_cols(1,min(ws.max_column,20),1,min(ws.max_row,30)): ws.column_dimensions[col[0].column_letter].width=min(60,max(10,max((len(str(z.value)) for z in col[(1 if ws.title=='Contents' else 0):] if z.value is not None),default=8)+2))
            if ws.title!='Contents': ws.freeze_panes='A2'
            for r in ws.iter_rows():
                for z in r:
                    if z.data_type=='f': z.data_type='s'
T=[(a,b,c.replace('Table S22','Supplementary Data 3') if isinstance(c,str) else str(c)) for a,b,c in T]
write(SDX,'Source Data. One sheet per figure panel; species values for Fig. 2a are in Supplementary Data 3.',T); print(len(T),[t[0] for t in T]); print([ (t[0],t[2]) for t in T if re.search(r'Table S|Fig',t[2])]); print(ORD_.head(2).to_string(),E12.to_string())

# ---- Extend Supplementary Data 8 and 10, and test flexibility within species

q['fr']=(q.unit.astype(str).str.len()%3==0)
def mhq(sp,v,low):
    a=b=0
    for s_ in np.unique(sp):
        k=sp==s_; n=k.sum(); A=(v&low&k).sum(); DD=(~v&~low&k).sum(); B=(v&~low&k).sum(); C=(~v&low&k).sum(); a+=A*DD/n; b+=B*C/n
    return a/b if b else np.nan
for f_ in (True,False):
    x=q[q.fr==f_].reset_index(drop=True); acc=x.acc.unique(); gi=[v for v in x.groupby('acc').groups.values()]; gi=[np.asarray(v) for v in gi]; sp_,v_,l_=x.sp.values.astype(str),x.v.values,x.low.values.astype(bool); bs=[]
    for _ in range(1000): I_=np.concatenate([gi[k] for k in rng.integers(0,len(gi),len(gi))]); bs.append(mhq(sp_[I_],v_[I_],l_[I_]))
    print(f_,len(x),int(v_.sum()),x[x.v].sp.value_counts().to_dict(),round(mhq(sp_,v_,l_),2),np.nanpercentile(bs,[2.5,97.5]).round(2))
    y=x[x.sp!='MYCTU']; print(' without M. tuberculosis',y.v.sum(),y[y.v].low.mean(),y[~y.v].low.mean())
G8=[]
def nice(d): return d
c8=X8['Contents']; T8=[(r.iloc[0],X8[r.iloc[0]],r.iloc[1]) for _,r in c8.iterrows() if r.iloc[0] in X8]
at=AT.merge(O[['rep','sp']].drop_duplicates('rep') if False else AT[[]],how='left',left_index=True,right_index=True) if False else AT.copy(); at=at[['rep','sp','g','side','unit','copies','ln','full','smp']].rename(columns={'rep':'species_genome','sp':'species','g':'genome','ln':'arm_bp','full':'whole_arm_in_contig','smp':'sample'})
T8=[(a,(at if a=='TIGR_between_samples' else b),(f'Copies of the unit in {len(at)} arms in genomes from different gut samples; Fig. 4i uses arms wholly within a contig, after the gene' if a=='TIGR_between_samples' else c)) for a,b,c in T8]
lo=LO_.drop(columns=['a','b']).rename(columns=dict(asm='genome',ph='phylum',kind='group',gu='gap_before_bp',gd='gap_after_bp',su='gene_before_same_strand',sd='gene_after_same_strand',sc='hairpin_score',n5='bases_before_gene',n3='bases_after_gene',pu='product_before',pd_='product_after',hp='hairpin',ar='array_beside')).drop(columns=['seq'],errors='ignore')
es=ES.rename(columns=dict(inserted='inserted_bp',pu='product_before',pd_='product_after',hp='hairpin')).drop(columns=['up','down'])
un=UI.loc[[i for i in UI.index if i.startswith(('~GCF_004349355.1|','~GCF_002846575.1|','~GCF_035156415.1|'))]].reset_index(); un.columns=['cluster','testable_copies','share_inserted','contexts']
nn=SRC_E['d']; ncx=nc.reset_index().rename(columns={'index':'cluster','fam':'cluster'}); ncx['domain']=[(AN_.get('cl|'+k) or [(None,None)])[0][1] for k in nc.index]
T8+=[('Layout_all_families',lay.rename(columns=dict(share='share_copies_with_arms',i_copies='testable_copies',i_genera='testable_genera',i_share='share_inserted_copies',i_contexts='contexts')),'All 11,259 named families: copies inserted between neighbors and copies with hairpin arms'),('Layout_six_families',SRC_E['a'],'Three signs in six families and control genes, with 95% intervals'),('Layout_copies',lo,'Copies read in one genome per genus, with hairpin score and arrays'),('Layout_empty_sites',es,'Copies aligned with the empty site of a relative'),('Layout_unnamed',un,'Three clusters of unnamed proteins with the same layout'),('Array_number_joint',SRC_E['b'],'Association of three families with array number, alone and jointly'),('Unnamed_beside_arrays',ncx,'Clusters of unnamed proteins beside arrays'),('Gut_raw_reads',nh['SRC8']['reads'],'Distance between flanks in raw reads of 13 gut samples')]
print([ (a,b.shape,list(b.columns)[:14]) for a,b,_ in T8[-8:]]); write(p8,'Supplementary Data 8. Genes beside STR arrays, families that mark insertions, and the TIGR02436 family',T8)
T10=[(r.iloc[0],X10[r.iloc[0]],r.iloc[1]) for _,r in X10['Contents'].iterrows() if r.iloc[0] in X10]
ra=RA[['sp','acc','name','product','gene','locus','cls','unit','c','r0','r1','len','plmean','low','aa','var','alleles']].rename(columns=dict(sp='proteome',acc='uniprot',cls='repeat_type',c='copies',r0='first_residue',r1='last_residue',len='protein_length',plmean='mean_confidence',low='flexible',aa='encoded_residues',var='varies_between_strains',alleles='unit_numbers'))
ig=IGd.reset_index().rename(columns=dict(prod='family',k='median_unit_bp',cp='median_copies',bp='median_gene_bp',frac='median_position',shift='share_frame_shifting')); re_=RES.rename(columns=dict(prod='family',asm='genome',k='unit_bp',cp='copies',aa='encoded_residues',H='share_histidine',HDE='share_His_Asp_Glu'))
T10+=[('Protein_structures',ra,'Repeats mapped on 12 predicted proteomes, with model confidence of the encoded residues'),('Flexible_regions',E12,'Share of repeats that encode flexible regions, with 95% intervals'),('Arrays_in_genes',ig,'Arrays wholly inside genes, by family, in 2,918 genomes'),('Arrays_in_genes_residues',re_,'Residues encoded by arrays in the families shown')]
write(p10,'Supplementary Data 10. Repeats in and between genes and along the chromosome',T10); print([(a,b.shape) for a,b,_ in T10[-4:]]); print(ig.head(3).to_string(), ra.head(2).to_string())

# ---- Update the text files and build the Word files

ra['copies']=RA['cp'].values; ig['family']=ig.family.replace('','(no product name)'); T10=[(a,(ra if a=='Protein_structures' else ig if a=='Arrays_in_genes' else b),c) for a,b,c in T10]; write(p10,'Supplementary Data 10. Repeats in and between genes and along the chromosome',T10)
m=open(MS+'/main_new_mid.md').read()
m=rp(m,'but only 13% of the stable ones (10–15%).','but only 13% of the stable ones (10–15%). The difference held when repeats were compared within species (odds ratio 3.3, 2.0–5.6).'); open(MS+'/main_new_mid.md','w').write(m)
b=open(MS+'/build.py').read()
if 'jumper=' not in b:
    b=rp(b,"orsi='10.1186/1471-2164-11-102')","orsi='10.1186/1471-2164-11-102',jumper='10.1038/s41586-021-03819-2',afdb='10.1093/nar/gkab1061',piovesan='10.1002/pro.4466',census='10.3390/genes11040407',delihas='10.1111/j.1365-2958.2007.06068.x',pfam='10.1093/nar/gkae997')")
    b=rp(b,"'mBio':'mBio'}","'mBio':'mBio','Protein Science':'Protein Sci.','Genes':'Genes'}")
    b=rp(b,"FIX={","FIX={'afdb':dict(year=2022),'delihas':dict(year=2008),'pfam':dict(year=2025),")
    print({k:(RFS.get(d,{}).get('title'),RFS.get(d,{}).get('page'),RFS.get(d,{}).get('issue_year'),RFS.get(d,{}).get('journal')) for k,d in dict(jumper='10.1038/s41586-021-03819-2',afdb='10.1093/nar/gkab1061',piovesan='10.1002/pro.4466',census='10.3390/genes11040407').items()})
    open(MS+'/build.py','w').write(b)
R_=pickle.load(open(W0+'/.cache/refs.pkl','rb')); R_['10.1093/nar/gkae997']=v['10.1093/nar/gkae997']; pickle.dump(R_,open(W0+'/.cache/refs.pkl','wb'))
sdm=open(MS+'/sidata.md').read()
sdm=re.sub(r'\*\*Supplementary Data 8\.\*\* .*','**Supplementary Data 8.** Gene families beside intergenic arrays; families that mark insertions between operon genes; the TIGR02436 gene in new species, in finished genomes, in structure comparisons and in the human microbiome; and the check against raw reads.',sdm)
sdm=re.sub(r'(\*\*Supplementary Data 10\.\*\* .*?), with the rules',r'\1, in 12 predicted proteomes and inside single gene families, with the rules',sdm); open(MS+'/sidata.md','w').write(sdm)
ck=open(MS+'/check.md').read()
ck=rp(ck,'- The TIGR02436 insertions between operon genes were not found in the literature searched, but that search was limited.','- The insertions of TIGR02436, GxxExxY and DUF559 genes between operon genes were not found in the literature searched, but that search was limited.')
ck=rp(ck,'- Gut genomes from metagenomes come from short reads. Arm lengths up to about 90 bp fit within one read, but no reads were checked for these genomes.','- Arm lengths in gut genomes were compared only where the arm lies wholly within a contig. An earlier version included arms cut by the end of a contig, which overstated the variation in *Akkermansia*. Raw reads from 13 samples agreed with the assembly in all 25 tests, but they cover four species.\n- The protein structures are AlphaFold predictions. Low model confidence is an indirect sign of flexibility, and 54 of the 90 variable in-frame repeats come from *M. tuberculosis*.\n- Roles of the candidate genes in Supplementary Note 1 are predictions from sequence. The names of the domains come from Pfam, not from experiments.')
ck=rp(ck,'| 10 (10 figures) |','| 6 (6 figures) |'); open(MS+'/check.md','w').write(ck)
cv=open(MS+'/cover.md').read()
i=cv.index('- The gene family most linked'); j=cv.index('The work should be useful')
cv=cv[:i]+'''- The two gene families most strongly linked to more arrays, TIGR02436 and GxxExxY, have no known function. Both mark small insertions between genes of an operon, about half of them with hairpin arms. A search of 11,259 families found only one other group with this layout. TIGR02436 insertions also occur in the human microbiome and differ between gut samples.
- Within genes, repeats concentrate in surface and restriction genes and in flexible parts of the encoded proteins. Repeats that vary between strains and keep the reading frame lie in flexible regions more often than stable ones (33% against 13%).
- One method applied to twelve species shows that unit number goes with gene state at 59% of the 431 loci that could be tested. New candidates include type III effectors of the rice pathogen *Xanthomonas oryzae*.

'''+cv[j:]; open(MS+'/cover.md','w').write(cv)
d_=open(MS+'/docs.py').read()
d_=rp(d_,'hmmer\'.split()',"hmmer jumper afdb pfam'.split()"); d_=rp(d_,"('Figure_7_','Figure_5_')","('Figure_4_','Figure_5_')")
d_=rp(d_,"This file contains Supplementary Figs. 1–13, Supplementary Tables 1–3 and descriptions of Supplementary Data 1–14.'); f=rdm('si')","This file contains Supplementary Note 1, Supplementary Figs. 1–18, Supplementary Tables 1–4 and descriptions of Supplementary Data 1–14.'); BD.body(s,rdm('note_filled')); f=rdm('si')")
d_=d_.replace("sh=BD.pic(s,small(f[i].split()[1]),160)","sh=BD.pic(s,small(f[i].split()[1]),160,maxh=195)").replace("d.add_heading('Figures',1)","d.add_heading('Figures',1)")
open(MS+'/docs.py','w').write(d_)
r=subprocess.run(['python3','-I',MS+'/assemble.py'],capture_output=True,text=True); print(r.stderr[-800:]); r=subprocess.run(['python3',MS+'/docs.py'],capture_output=True,text=True); print(r.stdout[-3000:],r.stderr[-1500:])
