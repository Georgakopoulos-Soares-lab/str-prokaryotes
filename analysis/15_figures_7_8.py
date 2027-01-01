# Values of the case-study figures (Fig. 5a-c, Supplementary Fig. 25); final version of the gene figures in 17_pathways_origin.py
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.

# ---- Prepare the values for the case-study figure

CO=CO.reset_index(drop=True); SW=SW.reset_index(drop=True); ENR=ENR.reset_index(drop=True)
vF=CO[CO['var']&(CO.top<.98)&(CO.k%3>0)].reset_index(drop=True); cs=list(CASES); Mo=pd.crosstab(vF.case,vF.cls).reindex(index=cs,columns=CLN).fillna(0).values; Mb=ENR.pivot_table(index='case',columns='cls',values='bp',aggfunc='sum').reindex(index=cs,columns=CLN).fillna(0).values; Me=Mo.sum(1,keepdims=True)*Mb/Mb.sum(1,keepdims=True); rng=np.random.default_rng(2); w=rng.multinomial(12,np.ones(12)/12,size=4000); B=(w@Mo)/np.maximum(w@Me,1e-9); VC=pd.DataFrame(dict(cls=CLN,obs=Mo.sum(0).astype(int),exp=Me.sum(0),ratio=Mo.sum(0)/Me.sum(0),lo=np.percentile(B,2.5,axis=0),hi=np.percentile(B,97.5,axis=0),species=(Mo>0).sum(0))).sort_values('ratio',ascending=False); print(VC.round(2).to_string())
PICK=[('Neisseria meningitidis','pilC',None),('Neisseria meningitidis','hupA',None),('Neisseria gonorrhoeae','','AACCC'),('Haemophilus influenzae','','AAGC'),('Haemophilus influenzae','','AAAC'),('Helicobacter pylori','','type I restriction'),('Campylobacter jejuni','','GDP-mannose 4,6'),('Yersinia pestis','yadE',None),('Xanthomonas oryzae','xopAP',None),('Xanthomonas oryzae','xopY',None),('Burkholderia pseudomallei group','','AAGCC'),('Mycobacterium tuberculosis','','PPE family')]
rows=[]
for c,g,x in PICK:
    q=SW[(SW.case==c)&(SW.switch>=.9)&(SW.n>=30)&SW.on.between(.12,.92)]; q=q[q.gene==g] if g else q[(q.unit==x)|q['prod'].str.contains(x,regex=False)]; rows.append(q.sort_values('alleles',ascending=False).iloc[0])
PK=pd.DataFrame(rows); print(PK[['case','k','unit','n','alleles','prod','gene','switch','on']].round(2).to_string())
SB=[]
for i,q in enumerate(rows):
    a=pickle.load(open(f"{N}/case/an_{q.case.replace(' ','_')}.pk",'rb')); u=a['U']; u=u[u.key==q.key]; on=(u.ins&(u.ps==0)).values; t=pd.DataFrame({'v':u.val.values,'on':on}).groupby('v').on.agg(['size','mean']); SB+= [(i,q.case,q.unit,q['prod'],int(v),int(s_),m) for v,s_,m in zip(t.index,t['size'],t['mean'])]
SB=pd.DataFrame(SB,columns='row case unit product units strains share_on'.split()); pickle.dump((VC,PK,SB,VT,ob,nu),open(N+'/fig6new.pkl','wb')); print(((SB.share_on>.2)&(SB.share_on<.8)).sum(),len(SB))


# ---- Draw the case-study figure

code_case=r'''
TC=['#2A8C82','#7A3E9D','#E0A526','#9AA7B3','#3B9AD1','#0B3C6F']; TL=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','5, 7 or 8 bp unit','6 or 9 bp unit']
fig=plt.figure(figsize=(nf.W,150*nf.MM)); a=fig.add_axes([.115,.60,.30,.335]); y=np.arange(12)[::-1]; left=np.zeros(12); tot=VT['var'].values
for i in range(6): v=VT[f't{i}'].values/tot*100; a.barh(y,v,left=left,color=TC[i],height=.72,label=TL[i],lw=.4,edgecolor='white'); left+=v
for yy_,r in zip(y,VT.itertuples()): a.text(102,yy_,f'{getattr(r,"var"):,}'.replace(',',',')+f' ({100*r.var_gene/getattr(r,"var"):.0f}%)',va='center',fontsize=6)
a.text(102,12.0,'Loci (in genes)',fontsize=6,va='center'); a.set_yticks(y,[it(SH[c])+f' ({n})' for c,n in zip(VT.case,VT.strains)]); a.set_xlim(0,100); a.set_ylim(-.6,11.6); a.set_xlabel('Variable repeat loci (%)'); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False); h,l=a.get_legend_handles_labels(); fig.legend(h,l,loc='upper left',bbox_to_anchor=(.02,.553),ncols=6,handlelength=1,columnspacing=.9)
b=fig.add_axes([.655,.60,.33,.335]); bins=np.linspace(0,1,21); b.hist(ob,bins=bins,color=nf.FIN,rwidth=.88); b.set_xlabel('Difference in the share of strains with an intact gene\nbetween reading frames of the repeat'); b.set_ylabel('Repeat loci'); b.text(.03,.95,f'{len(ob)} loci in genes of 12 species\n{100*np.mean(np.array(ob)>=.8):.0f}% at 0.8 or more\n(shuffled frames: {100*np.mean(nu):.2f}%)',transform=b.transAxes,va='top',fontsize=6); b.set_xlim(0,1.0)
c=fig.add_axes([.335,.075,.33,.40]); NM=['Pilus adhesin PilC','Hemoglobin receptor HupA','DNA methyltransferase','Acyltransferase','Phosphoethanolamine transferase','Type I restriction enzyme','GDP-mannose dehydratase','Adhesin YadE','Type III effector XopAP','Type III effector XopY','LprI family protein','PPE family protein']
for i in range(12):
    q=SB[SB.row==i]; yy_=11-i; s=3+34*np.sqrt(q.strains/q.strains.sum()); on=q.share_on>=.5; c.plot([q.units.min(),q.units.max()],[yy_]*2,color=nf.LG,lw=.6,zorder=0); c.scatter(q.units[on],[yy_]*on.sum(),s=s[on],color=nf.FIN,lw=.5,zorder=2); c.scatter(q.units[~on],[yy_]*(~on).sum(),s=s[~on],facecolor='white',edgecolor=nf.MAG,lw=.8,zorder=2)
c.set_yticks(range(12),[f'{n}, '+it(SH[p.case])+f' ({p.unit})' for n,p in zip(NM,PK.itertuples())][::-1]); c.tick_params(axis='y',length=0); c.set_ylim(-.7,11.7); c.set_xlim(1.5,29); c.set_xlabel('Units in the repeat'); c.scatter([],[],s=16,color=nf.FIN,label='gene intact'); c.scatter([],[],s=16,facecolor='white',edgecolor=nf.MAG,lw=.8,label='gene disrupted'); c.legend(loc='lower right',bbox_to_anchor=(1.02,1.0),ncols=2)
d=fig.add_axes([.865,.075,.125,.40]); q=VC[VC.exp>=4.5]; yq=np.arange(len(q))[::-1]; sig=(q.lo>1)|(q.hi<1); nf.forest(d,q.ratio,np.maximum(q.lo,.06),q.hi,yq,nf.FIN,fill=sig.values); nf.logt(d,'x',[.1,.3,1,3,10],['0.1','0.3','1','3','10']); d.set_xlim(.055,11); d.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nm={'Hypothetical or uncharacterized':'Hypothetical protein','Pili, adhesins, autotransporters':'Pili, adhesins','Sugar polymers: LPS, capsule':'LPS, capsule','Replication, repair, recombination':'Replication, repair','Cell wall, division':'Cell wall, division'}; d.set_yticks(yq,[f'{nm.get(k,k)} ({o})' for k,o in zip(q.cls,q.obs)]); d.tick_params(axis='y',length=0); d.set_ylim(-.7,len(q)-.3); d.set_xlabel('Variable repeats,\nobserved / expected')
nf.letter(a,'a',dx=-58,dy=4); nf.letter(b,'b',dx=-24,dy=4); nf.letter(c,'c',dx=-163,dy=4); nf.letter(d,'d',dx=-84,dy=4)
'''
exec(code_case)
# Shows: Figure_6: case studies in 12 species: repeat types that vary, gene state by reading frame, 12 switched genes and gene classes. Frames differ by 0.8 or more at 59% of 431 loci, against 0.03% for shuffled frames.
# Methods: Figure_6_case_studies.pdf, Figure_6_case_studies.png
# 1. Took up to 200 finished genomes for each of 12 species and matched repeats between strains by the 12 bases on each side.
# 2. Kept loci found in at least 20% of strains; a locus is variable if strains differ in unit number.
# 3. Called a gene intact if the repeat lies in a gene that the RefSeq annotation does not mark as a pseudogene.
# 4. Compared the share of intact genes between reading frames with at least three strains each; shuffled frames give the chance level.
# 5. Expected counts by gene class follow the coding length of each class in each species; bars are 95% intervals from resampling species.
p_=save(fig,'Figure_6_case_studies')


# ---- Draw the figure on gene content against repeat number and unit number

code_num=r'''
PR=['Genome size','Toxin-antitoxin','Restriction-modification','Transposase, integrase','Phage']; PN=['Genome size','Toxin–antitoxin genes','Restriction–modification genes','Transposase, integrase genes','Phage genes']
fig=plt.figure(figsize=(nf.W,132*nf.MM)); yb=np.arange(5)[::-1]
def fr(ax,sets,lab,xl,tk):
    k=len(sets)
    for j,(b,lo,hi,c,m,l,f) in enumerate(sets): nf.forest(ax,b,lo,hi,yb+(k-1)/2*.3-j*.3,c,m,fill=f,label=l)
    ax.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); ax.set_xlim(*xl); ax.set_xticks(tk); ax.set_ylim(-.6,4.6); ax.set_title(lab); ax.tick_params(axis='y',length=0); ax.set_yticks(yb,[])
ax=[fig.add_axes([x,.60,w_,.315]) for x,w_ in ((.185,.155),(.355,.155),(.565,.13),(.708,.13),(.851,.13))]
for a,o in zip(ax[:2],('Number of arrays','Units per array')):
    S1=[]
    for s_,c_,m_ in (('Finished genomes',nf.FIN,'o'),('New species',nf.ISO,'s')): q=BS[(BS.outcome==o)&(BS.set==s_)].set_index('pred').loc[PR]; S1.append((q.b.values,(q.b-1.96*q.se).values,(q.b+1.96*q.se).values,c_,m_,s_,(q.p<.05).values))
    fr(a,S1,o,(-.13,.52),[0,.25,.5])
ax[0].set_yticks(yb,PN); from matplotlib.lines import Line2D
fig.legend([Line2D([],[],marker='o',color=nf.FIN,ms=3.4,lw=.8),Line2D([],[],marker='s',color=nf.ISO,ms=3.4,lw=.8)],['finished genomes','new species'],loc='upper left',bbox_to_anchor=(.18,.535),ncols=2); fig.text(.348,.988,'Between species',ha='center',va='top',fontsize=7,fontweight='bold'); fig.text(.773,.988,'Between strains of one species (12 species)',ha='center',va='top',fontsize=7,fontweight='bold')
sm_=pd.concat([DONE[c][2] for c in CASES])
for a,o,t in zip(ax[2:],('Number of arrays','Units, 1–4 bp repeats','Units, 5–9 bp repeats'),('Number of arrays','Units, 1–4 bp','Units, 5–9 bp')):
    q=MT[MT.outcome==o].set_index('pred').loc[PR]; 
    for yy_,p in zip(yb,PR): v=sm_[(sm_.outcome==o)&(sm_.pred==p)].b.values; a.plot(v,np.full(len(v),yy_)-.24,'|',ms=4,color='#9AA7B3',mew=.7,zorder=1)
    fr(a,[(q.b.values,q.lo.values,q.hi.values,nf.ACC,'D','',(q.p<.05).values)],t,(-.75,.98),[-.5,0,.5])
fig.text(.348,.546,'Effect (SD per SD)',ha='center',va='center',fontsize=7); fig.text(.773,.546,'Effect (SD per SD)',ha='center',va='center',fontsize=7)
fig.legend([Line2D([],[],marker='D',color=nf.ACC,ms=3.4,lw=.8),Line2D([],[],marker='|',ls='',color='#9AA7B3',ms=5,mew=.7)],['combined','single species'],loc='upper left',bbox_to_anchor=(.66,.535),ncols=2)
c1=fig.add_axes([.085,.085,.245,.345]); c2=fig.add_axes([.415,.085,.245,.345]); e=fig.add_axes([.80,.085,.185,.345])
for a,J,un,lim in ((c1,JP,'arrays',(-1.5,1.5)),(c2,JU,'odds of six or more units',(-1.5,1.5))):
    a.plot(J.b,J.b_new,'.',ms=1.1,color='#C9CED4',rasterized=True,zorder=0,mew=0); r=J[J.robust]; a.errorbar(r.b,r.b_new,xerr=1.96*r.se,yerr=1.96*r.se_new,fmt='none',ecolor='#9FB3C8',elinewidth=.4,zorder=1); up=r.bc>0; a.plot(r.b[up],r.b_new[up],'o',ms=3,color=nf.FIN,zorder=2); a.plot(r.b[~up],r.b_new[~up],'s',ms=2.8,color=nf.MAG,zorder=2)
    a.plot(lim,lim,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.axhline(0,color=nf.LG,lw=.5,zorder=0); a.axvline(0,color=nf.LG,lw=.5,zorder=0); a.set_xlim(*lim); a.set_ylim(*lim); a.set_xticks([-1,0,1]); a.set_yticks([-1,0,1]); a.set_xlabel(f'Family present: log$_2$ change in\n{un}, finished genomes'); a.set_ylabel('Same, new species'); a.set_title(f'{len(r)} of {len(J):,} families pass')
fb=JP[JP.name=='four helix bundle protein'].iloc[0]; c1.annotate('four helix bundle',(fb.b,fb.b_new),xytext=(.25,1.32),fontsize=6,arrowprops=dict(arrowstyle='-',lw=.5,color=nf.INK,shrinkA=1,shrinkB=2),ha='center')
ol=['Number of arrays','Number of G/C tracts','Units, 5–9 bp repeats','Units, 1–4 bp repeats']; rng=np.random.default_rng(1)
for i,o in enumerate(ol): v=np.sort(H2[o].dropna().values)*100; e.plot(v,3-i+np.linspace(-.22,.22,len(v)),'o',ms=2.6,mfc='white',mec=nf.FIN,mew=.6); e.plot([np.median(v)]*2,[3-i-.33,3-i+.33],color=nf.INK,lw=1.2)
e.set_yticks(range(4),['Number of arrays','Number of G/C tracts','Units, 5–9 bp','Units, 1–4 bp'][::-1]); e.tick_params(axis='y',length=0); e.set_xlim(0,102); e.set_xlabel('Variance between strains\nexplained by ancestry (%)'); e.set_ylim(-.6,3.6)
nf.letter(ax[0],'a',dx=-88,dy=12); nf.letter(ax[2],'b',dx=-10,dy=12); nf.letter(c1,'c',dx=-26,dy=8); nf.letter(c2,'d',dx=-26,dy=8); nf.letter(e,'e',dx=-62,dy=8)
'''
exec(code_num)
# Shows: Figure_7: gene content against repeat number and unit number, forest and scatter plots, between and within species. 42 gene families pass for number of arrays, 4 for units per array.
# Methods: Figure_7_number_and_units.pdf, Figure_7_number_and_units.png
# 1. Between species: phylogenetic regression with all five predictors, genome size and GC content in one model, in finished genomes and in new species.
# 2. Units per array is the log2 odds that an array of 5-9 bp units has six or more copies, in species with at least five arrays.
# 3. Within species: mixed models with ancestry from shared core-gene alleles, combined over species by random effects.
# 4. Families: presence or absence, tested one family at a time; passing means p < 0.05 with the same sign in both sets and 5% false discovery rate after inflation correction.
# 5. Bars are 95% intervals; filled marks in a and b have p < 0.05.
p_=save(fig,'Figure_7_number_and_units')


# ---- Draw the figure on where repeats sit: genes, gene classes, intergenic gaps and chromosome position

F5a=xl.parse('Fig5a'); F5b=xl.parse('Fig5b')
code_where=r'''
ok_=X_.ok.values; ovp=X_.order.values[ok_]; fig=plt.figure(figsize=(nf.W,168*nf.MM)); fmt=lambda v:f'{v:.1f}' if v>=.95 else f'{v:.2f}'.lstrip('0')
a=fig.add_axes([.145,.785,.195,.165]); ya=[2,1,0]; ca=[nf.GCc,nf.ISO,nf.FIN]
for y_,r,c_ in zip(ya,F5a.itertuples(),ca): nf.forest(a,[r.ratio],[r.lo],[r.hi],[y_],c_,'o')
nf.logt(a,'x',[.1,.3,1,3]); a.set_xlim(.07,3.6); a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_yticks(ya,['G/C tracts ≥8 bp','4, 5, 7, 8 bp units','3, 6, 9 bp units']); a.tick_params(axis='y',length=0); a.set_ylim(-.6,2.6); a.set_xlabel('Rate in genes / between genes')
b=fig.add_axes([.145,.545,.195,.165])
for c_,k_,m_,l_ in ((nf.GCc,'gc_tracts','o','G/C tracts'),(nf.ISO,'units_4578','s','4, 5, 7, 8 bp units')): v=F5b[k_]/F5b[k_].mean(); b.plot(F5b.position_percent,v,'-',color=c_,lw=.9); b.plot(F5b.position_percent,v,m_,color=c_,ms=2.6,label=l_)
b.axhline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_xlabel('Position in gene (% of length)'); b.set_ylabel('Relative to average'); b.legend(loc='upper center'); b.set_xlim(0,100); b.set_ylim(.7,None)
h=fig.add_axes([.585,.545,.375,.375]); nmc={'Hypothetical or uncharacterized':'Hypothetical','Pili, adhesins, autotransporters':'Pili, adhesins','Sugar polymers: LPS, capsule':'LPS, capsule','Replication, repair, recombination':'Replication, repair','Other lipoproteins, membrane':'Other membrane','Polyketide, peptide synthases':'Polyketide, peptide synthases'}
Pv=FC.pivot(index='cls',columns='repeat',values='ratio')[RC]; Lo=FC.pivot(index='cls',columns='repeat',values='lo')[RC]; Hi=FC.pivot(index='cls',columns='repeat',values='hi')[RC]; od=[c for c in Pv['G/C tract'].sort_values(ascending=False).index]; M_=np.log2(Pv.loc[od].values); sg_=((Lo.loc[od]>1)|(Hi.loc[od]<1)).values
from matplotlib.colors import LinearSegmentedColormap; cm=LinearSegmentedColormap.from_list('d',['#A34A00','#E9A66B','#FFFFFF','#7FB2DA','#0B3C6F']); im=h.imshow(M_,cmap=cm,vmin=-2,vmax=2,aspect='auto')
for i in range(M_.shape[0]):
    for j in range(6): h.text(j,i,fmt(2**M_[i,j]),ha='center',va='center',fontsize=5.2,color='white' if abs(M_[i,j])>1.25 else (nf.INK if sg_[i,j] else '#7A7A7A'),fontweight='bold' if sg_[i,j] else 'normal')
h.set_xticks(range(6),['A/T\ntract','G/C\ntract','2 or 4','3','5, 7, 8','6 or 9']); h.xaxis.tick_top(); h.set_yticks(range(len(od)),[nmc.get(c,c) for c in od]); h.tick_params(length=0); [s.set_visible(False) for s in h.spines.values()]; h.set_ylabel(''); h.text(3.5,-3.0,'Unit length (bp)',ha='center',va='center',fontsize=6.5); h.plot([1.6,5.4],[-2.55,-2.55],color=nf.INK,lw=.5,clip_on=False)
cb=fig.add_axes([.968,.62,.008,.22]); cbar=fig.colorbar(im,cax=cb); cbar.set_ticks([-2,-1,0,1,2],labels=['¼','½','1','2','4']); cbar.outline.set_visible(False); cb.tick_params(length=1.5,labelsize=5.5); cb.set_title('Obs./\nexp.',fontsize=5.5,pad=3,loc='center')
c=fig.add_axes([.145,.30,.195,.17]); 
for k,(t_,l_,c_,m_) in enumerate((('convergent (3′ ends only)','gene ends only',nf.FIN,'o'),('same direction','one of each',nf.GREY,'^'),('divergent (promoters only)','promoters only',nf.MAG,'s'))):
    q=IGO[IGO.gap==t_].set_index('repeat').loc[['array, 5-9 bp unit, 4+ copies','G/C tract','A/T tract','2 or 4 bp unit']]; nf.forest(c,q.ratio,q.lo,q.hi,np.arange(4)[::-1],c_,m_,label=l_)
nf.logt(c,'x',[.5,1,2],['0.5','1','2']); c.set_xlim(.43,2.3); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.set_yticks(range(4),['Arrays (5–9 bp)','G/C tracts','A/T tracts','2 or 4 bp units'][::-1]); c.tick_params(axis='y',length=0); c.set_ylim(-.6,3.6); c.set_xlabel('Between genes, observed / expected'); c.legend(loc='upper center',bbox_to_anchor=(.32,-.27),ncols=3,columnspacing=.7,handletextpad=.1)
e=fig.add_axes([.065,.055,.275,.125]); xb=(np.arange(10)+.5)/10; CV={}
E_=S_['E'][ok_]; o_=S_['o'][ok_].sum(3)
for l_,O_,Ex,c_,m_ in (('ribosomal genes',S_['rb'][ok_],S_['bp'][ok_],'#8A8A8A','^'),('phage genes',S_['cod'][ok_][:,:,ci['Phage']]/1000,S_['bp'][ok_],'#8A8A8A','v'),('G/C tracts',o_[:,:,1],E_[:,:,1],nf.GCc,'o'),('A/T tracts',o_[:,:,0],E_[:,:,0],nf.ATc,'D'),('arrays',S_['oa'][ok_].sum(2),S_['bp'][ok_],nf.FIN,'s')):
    r_=curve(O_,Ex,ovp); CV[l_]=r_; e.fill_between(xb,r_[1],r_[2],color=c_,alpha=.13,lw=0); e.plot(xb,r_[0],'-',color=c_,lw=.9,ls='-' if 'genes' not in l_ else (0,(3,1.5))); e.plot(xb,r_[0],m_,color=c_,ms=2.4,label=l_)
nf.logt(e,'y',[.5,1,2],['0.5','1','2']); e.set_ylim(.38,3.4); e.set_xlim(0,1); e.set_xticks([0,.5,1],['origin\n(early)','half way','terminus\n(late)']); e.set_ylabel('Relative to\nexpected'); e.legend(loc='lower left',bbox_to_anchor=(-.02,1.0),ncols=5,columnspacing=.6,handletextpad=.05,fontsize=5.6)
f=fig.add_axes([.585,.055,.375,.415]); q=PS.set_index(['what','how']); L4=[('Ribosomal protein genes',('ribosomal protein genes','per Mb'),'#8A8A8A'),('Phage genes',('Phage','bp per Mb'),'#8A8A8A'),None]+[(n_,(k_,'vs composition'),nf.FIN) for n_,k_ in (('A/T tracts','A/T tract'),('G/C tracts','G/C tract'),('2 or 4 bp units','2 or 4 bp unit'),('3 bp units','3 bp unit'),('5, 7 or 8 bp units','5, 7 or 8 bp unit'),('6 or 9 bp units','6 or 9 bp unit'))]+[('Arrays, all',('array, 5–9 bp unit','per Mb'),nf.FIN),('Arrays, between genes',('array, 5–9 bp unit','intergenic, per intergenic Mb'),nf.FIN),('Arrays, in genes',('array, 5–9 bp unit','in genes, per coding Mb'),nf.FIN),None]+[('Variable: '+n_,v_,nf.ACC) for n_,v_ in VPL]
yt=[];yl=[];y_=len(L4)
for it_ in L4:
    y_-=1
    if it_ is None: continue
    n_,k_,c_=it_; r=q.loc[k_][['late_early','lo','hi']].values.astype(float) if isinstance(k_[0],str) else np.array(k_[:3],float); nf.forest(f,[r[0]],[r[1]],[r[2]],[y_],c_,'o' if c_!=nf.ACC else 'D',fill=[(r[1]>1)|(r[2]<1)]); yt.append(y_); yl.append(n_); f.text(2.72,y_,f'{r[0]:.2f}',va='center',ha='right',fontsize=6)
nf.logt(f,'x',[.3,.5,1,2],['0.3','0.5','1','2']); f.set_xlim(.24,2.8); f.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); f.set_yticks(yt,yl); f.tick_params(axis='y',length=0); f.set_ylim(-.7,len(L4)-.4); f.set_xlabel('Late-replicating third / early third')
for x_,l_,d_ in ((a,'a',-72),(b,'b',-72),(h,'c',-112),(c,'d',-72),(e,'e',-32),(f,'f',-112)): nf.letter(x_,l_,dx=d_,dy=6 if l_!='c' else 34)
'''
VPL=[(l,r[1:4]) for l,r in zip(('all repeats','single-base tracts','','2–4 bp units','5–9 bp units'),varpos(vp)) if l and l!='single-base tracts']
exec(code_where); p_=save(fig,'Figure_5_where_repeats_sit'); print(PS[PS.what=='array, 5–9 bp unit'].round(2).to_string(),len(os.listdir(N+'/win')))


# ---- Adjust the layout of the figure on where repeats sit

i_=code_where.index("for x_,l_,d_ in ((a,'a'"); code_where=code_where[:i_]+"""for l_,x_,y_ in (('a',.006,.955),('b',.006,.715),('c',.415,.985),('d',.006,.478),('e',.006,.232),('f',.415,.478)): fig.text(x_,y_,l_,fontsize=8,fontweight='bold',va='center')
"""
code_where=code_where.replace("e=fig.add_axes([.065,.055,.275,.125])","e=fig.add_axes([.085,.055,.265,.118])").replace("bbox_to_anchor=(-.02,1.0),ncols=5,columnspacing=.6,handletextpad=.05,fontsize=5.6","bbox_to_anchor=(-.02,.98),ncols=3,columnspacing=.8,handletextpad=.05,fontsize=6").replace("cb=fig.add_axes([.968,.62,.008,.22])","cb=fig.add_axes([.97,.56,.008,.18])").replace("cb.set_title('Obs./\\nexp.',fontsize=5.5,pad=3,loc='center')","cb.set_title('obs. /\\nexp.',fontsize=5.5,pad=3,loc='left',x=-1.5)").replace("e.plot(xb,r_[0],'-',color=c_,lw=.9,ls=","e.plot(xb,r_[0],color=c_,lw=.9,ls=").replace("[.585,.545,.375,.375]","[.585,.545,.37,.375]")
exec(code_where); p_=save(fig,'Figure_5_where_repeats_sit'); print(len(os.listdir(N+'/win')))


# ---- Finalise the origin-to-terminus analysis, redraw Figure 5 and draw the new supplementary figure

print(position_all(),X_.ok.sum(),X_[X_.ok].genus_.nunique()); PS=summary(X_,S_,X_.ok); vp=variation(); vp['order']=Q.order.reindex(vp.a).astype(str).values; vp['var']=vp.mx>vp.mn; vp['c']=np.where(vp.k==1,np.where(np.isin(vp.unit&3,(1,2)),1,0),np.where(vp.k<=4,2,3)); VP=varpos(vp); VPL=[(l,r[1:4]) for l,r in zip(('all repeats','','','2–4 bp units','5–9 bp units'),VP) if l]; nvs=vp[vp['var']].a.nunique()
print(nvs,vp.a.nunique(),len(vp)); print(PS[['what','how','late_early','lo','hi']].round(3).to_string()); print([(r[0],np.round(r[1:4],2)) for r in VP])
v=X_['ldp_']; okp=X_.ok&v.notna(); q3=np.nanquantile(v[okp],[1/3,2/3]); GRW=[]
for t_,m in (('fast',v<=q3[0]),('middle',(v>q3[0])&(v<=q3[1])),('slow',v>q3[1])): s=summary(X_,S_,okp&m); s['group']=t_; s['species']=int((okp&m).sum()); s['median_doubling_h']=float(2**np.median(v[okp&m])); GRW.append(s)
GRW=pd.concat(GRW); print(GRW.groupby('group')[['species','median_doubling_h']].first()); print(GRW[(GRW.how=='vs composition')|(GRW.what.str.startswith('array')&(GRW.how=='per Mb'))|GRW.what.str.startswith('ribos')].pivot(index='what',columns='group',values='late_early').round(2).to_string())
exec(code_where)
# Shows: Figure_5: where repeats sit: rates in and between genes, by gene class, and by position from replication origin to terminus. Ribosomal and phage genes change with position; most repeat types change by a tenth or less.
# Methods: Figure_5_where_repeats_sit.pdf, Figure_5_where_repeats_sit.png
# 1. Placed every repeat of 11,900 finished genomes in a gene or between genes; genes were classed by annotated name.
# 2. Expected counts follow coding length by class, intergenic length by gene orientation, and local base composition along the chromosome.
# 3. Took origin and terminus from the cumulative GC skew of one circular chromosome per species; kept clear, balanced cases.
# 4. No genome counts for more than 20 repeats; bars are 95% intervals from resampling taxonomic orders.
p_=save(fig,'Figure_5_where_repeats_sit')
F5c=xl.parse('Fig5c'); fig=plt.figure(figsize=(nf.W,88*nf.MM)); a=fig.add_axes([.235,.13,.27,.80]); n_=len(F5c); y=np.r_[np.arange(9)+7,np.arange(n_-9)][::-1] if n_==15 else np.arange(n_)[::-1]; y=[]; k=n_; 
for i in range(n_): y.append(k-i-(0.7 if F5c.kind[i]=='p' else 0))
nf.forest(a,F5c.ratio,np.maximum(F5c.ratio-1.96*F5c.se,.15),F5c.ratio+1.96*F5c.se,y,nf.GCc,fill=(F5c.q<.05).values); nf.logt(a,'x',[.25,.5,1,2,4],['0.25','0.5','1','2','4']); a.set_xlim(.18,7); a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_yticks(y,[f'{n} ({o})' for n,o in zip(F5c.name,F5c.obs)]); a.tick_params(axis='y',length=0); a.set_xlabel('G/C tracts, observed / expected'); a.text(-.02,(y[8]+y[9])/2 if n_==15 else 0,'',transform=a.get_yaxis_transform())
b=fig.add_axes([.70,.13,.285,.68]); L=[('Ribosomal protein genes','ribosomal protein genes','per Mb'),('Phage genes','Phage','bp per Mb'),('A/T tracts','A/T tract','vs composition'),('G/C tracts','G/C tract','vs composition'),('2 or 4 bp units','2 or 4 bp unit','vs composition'),('3 bp units','3 bp unit','vs composition'),('5, 7 or 8 bp units','5, 7 or 8 bp unit','vs composition'),('6 or 9 bp units','6 or 9 bp unit','vs composition'),('Arrays','array, 5–9 bp unit','per Mb')]
for j,(g_,c_,m_) in enumerate((('fast',nf.MAG,'o'),('middle',nf.GREY,'^'),('slow',nf.FIN,'s'))):
    q=GRW[GRW.group==g_].set_index(['what','how']); r=np.array([q.loc[(w_,h_)][['late_early','lo','hi']].values.astype(float) for _,w_,h_ in L]); nf.forest(b,r[:,0],r[:,1],r[:,2],np.arange(9)[::-1]+.26-.26*j,c_,m_,ms=2.9,fill=(r[:,1]>1)|(r[:,2]<1),label=f'{g_} ({int(q.species.iloc[0])} species, median {q.median_doubling_h.iloc[0]:.1f} h)')
nf.logt(b,'x',[.25,.5,1,2],['0.25','0.5','1','2']); b.set_xlim(.15,3.2); b.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(range(9),[l[0] for l in L][::-1]); b.tick_params(axis='y',length=0); b.set_ylim(-.6,8.6); b.set_xlabel('Late-replicating third / early third')
from matplotlib.lines import Line2D
b.legend([Line2D([],[],marker=m_,color=c_,ms=3,lw=.8) for c_,m_ in ((nf.MAG,'o'),(nf.GREY,'^'),(nf.FIN,'s'))],[f"{g_}: {int(GRW[GRW.group==g_].species.iloc[0])} species, median {GRW[GRW.group==g_].median_doubling_h.iloc[0]:.1f} h" for g_ in ('fast','middle','slow')],loc='lower left',bbox_to_anchor=(-.3,1.0),title='Predicted doubling time',title_fontsize=6,alignment='left')
fig.text(.006,.965,'a',fontsize=8,fontweight='bold'); fig.text(.545,.965,'b',fontsize=8,fontweight='bold')
# Shows: Supplementary_Figure_8: G/C tracts in gene families, and late over early replication ratio in fast, middle and slow growing species.
# Methods: Supplementary_Figure_8_families_and_growth.pdf, Supplementary_Figure_8_families_and_growth.png
# 1. Families and processes: G/C tracts of 8 bp or more against the number expected from coding length and each genome's rate.
# 2. Species were split into three equal groups by doubling time predicted from codon usage.
# 3. Ratios compare the last and first 30% of the way from origin to terminus; bars are 95% intervals from resampling orders.
p_=save(fig,'Supplementary_Figure_8_families_and_growth')
pickle.dump((X_,S_,PS,GRW,VP,vp,BS,H2,CV),open(N+'/position.pkl','wb'))

