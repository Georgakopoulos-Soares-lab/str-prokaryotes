"""Final figure numbers, Source Data and Supplementary Data 9 and 10

Original analysis cells in the order they were run. Run 00_setup.py first, in the same Python session.
"""

# ---- Save the new figures and renumber the others
prev=W0+'/.cache/figprev2'
if not os.path.exists(prev): shutil.copytree(FG,prev)
for f in os.listdir(FG): os.remove(FG+f)
cpy=[(x,x) for x in ('Figure_1_overview','Figure_2_size_temperature','Figure_3_number_not_length')]+[('Figure_4_operon_insertions','Figure_5_operon_insertions'),('Figure_5_repeats_in_genes','Figure_6_repeats_in_genes'),('Figure_6_switching','Figure_8_switching')]+[(STEM_old[k],STEM[k]) for k in sn if k in STEM_old]
for a_,b_ in cpy:
    for e_ in ('png','pdf'): shutil.copy(f'{prev}/{a_}.{e_}',f'{FG}{b_}.{e_}')
s=open(N+'/src/sfig_repair.py').read().replace('HH=200','HH=207').replace("fontsize=6.3,fontweight='bold',va='center',ha='left' if False else 'right' if False else 'left')","fontsize=6.3,fontweight='bold',va='center',ha='left',bbox=dict(fc='white',ec='none',pad=.6),zorder=5)").replace("a.text(-.02,","a.text(.03,"); open(N+'/src/sfig_repair.py','w').write(s)
# Shows: Figure_4_repair_uptake_pathways: presence of repair, recombination, uptake and exchange genes against the number of STR arrays in finished genomes and new species, with pathways and a laboratory comparison. Species with DnaE2 have 0.85 times as many arrays in both sets.
# Methods: Figure_4_repair_uptake_pathways.png, Figure_4_repair_uptake_pathways.pdf
# 1. Identified genes by annotated product name in 11,897 finished genomes and 12,994 species without one.
# 2. Regressed array number and other repeat measures on presence of each gene, with the tree, genome size and GC content in the model; bars are 95% intervals.
# 3. Pathway effects are per standard deviation of gene content; only pathways that replicate in both sets are shown.
# 4. Counted STR changes per 10,000 generations in evolved E. coli populations with mismatch repair intact or lost.
fig,n4=drawfig(open(N+'/src/fig4_repair.py').read()); fig.savefig(FG+'Figure_4_repair_uptake_pathways.pdf'); fig.savefig(FG+'Figure_4_repair_uptake_pathways.png',dpi=500); plt.close('all')
# Shows: Figure_7_accessory_genes: repeats per base in accessory genes relative to conserved genes across 227 genera and twelve species. Accessory families carry 1.53 times as many arrays; genes without a known function 3.66 times.
# Methods: Figure_7_accessory_genes.png, Figure_7_accessory_genes.pdf
# 1. Called a family conserved if at least 95% of the species in a genus have it, and accessory otherwise.
# 2. Compared repeats per coding base within each genome and combined genomes; intervals resample taxonomic orders.
# 3. Repeated the test against repeats expected from base composition and within the same functional class.
# 4. In twelve species, called genes in at least 95% of strains core, after assigning pseudogenes by their neighbors.
fig,n7=drawfig(open(N+'/src/fig7_accessory.py').read()); fig.savefig(FG+'Figure_7_accessory_genes.pdf'); fig.savefig(FG+'Figure_7_accessory_genes.png',dpi=600); plt.close('all')
# Shows: Supplementary_Figure_9_repair_uptake_genes: arrays in species with each of 74 genes relative to species without it, in finished genomes and new species. Six genes replicate in both sets.
# Methods: Supplementary_Figure_9_repair_uptake_genes.png, Supplementary_Figure_9_repair_uptake_genes.pdf
# 1. Phylogenetic regression of array number on presence of one gene at a time, with genome size and GC content; bars are 95% intervals.
fig,_x=drawfig(s); fig.savefig(FG+STEM['repairgenes']+'.pdf'); fig.savefig(FG+STEM['repairgenes']+'.png',dpi=500); print(render_check(fig,final_width_in=7.09,min_pt=5)); plt.close('all')
# Shows: Supplementary_Figure_18_accessory_genes: accessory against core genes by species, repeat type and functional class, and odds that a repeat varies. Repeats in accessory genes are more likely to vary, odds ratio 1.79.
# Methods: Supplementary_Figure_18_accessory_genes.png, Supplementary_Figure_18_accessory_genes.pdf
# 1. Ratios of repeats per coding base in twelve species, with proteins clustered at 80% or 50% identity; intervals resample clusters.
# 2. The same ratio by functional class in 227 genera; intervals resample taxonomic orders.
# 3. Odds ratio over strata of species, repeat type and unit number; intervals resample loci.
fig,_x=drawfig(open(N+'/src/sfig_accessory.py').read()); fig.savefig(FG+STEM['accessory']+'.pdf'); fig.savefig(FG+STEM['accessory']+'.png',dpi=500); plt.close('all'); print(sorted(os.listdir(FG))[:12],len(os.listdir(FG)))

# ---- Update Source Data and Supplementary Data 9 and 10
T_=[]
for a,b,c in S_:
    m=re.fullmatch(r'(S?)Fig(\d+)([a-j]*)',a)
    if m[1]:
        k=inv_[int(m[2])]
        if k not in sn: continue
    T_.append((f"SFig{sn.index(k)+1}{m[3]}" if m[1] else f"Fig{mainmap.get(m[2],m[2])}{m[3]}",b,c))
nice=lambda d:d.assign(fold=2.0**d.b,low=2.0**(d.b-1.96*d.se),high=2.0**(d.b+1.96*d.se))
RT=RS.copy(); RT['measure']=RT.y.map({'y_arr':'array number','y_oe':'STR excess','y_gc':'G/C tracts','y_at':'A/T tracts','y_24':'2-4 bp units'}); RT['set']=RT.set.map({'finished':'finished genomes','new':'new species'}); RT['families_as_covariate']=RT.nfx.map({0:'no',1:'yes'}); RT=nice(RT)[['system','gene','set','measure','families_as_covariate','N','n','b','se','p','q','fold','low','high','lam']].rename(columns=dict(N='species',n='species_with_gene',b='effect_log2',lam='lambda'))
RT['system']=RT.system.str.replace('defence','defense'); shown=[g for _,gg in SEL for g in gg]; f4=RT[(RT.families_as_covariate=='no')&RT.gene.isin(shown)]
pw=PWk[PWk.replicated].copy(); keep={(a,b) for a,b,_ in PAS}; pw=pw[[ (n,s_) in keep for n,s_ in zip(pw.name,pw.src)]]
lt=pd.read_excel(bk+'/Source_Data.xlsx',sheet_name='SFig17c')
T_+=[('Fig4a',f4[f4.measure=='array number'],'Array number and presence of repair, recombination, uptake and exchange genes'),('Fig4b',f4[f4.measure!='array number'],'The same genes against other repeat measures'),('Fig4c',pw,'Pathway gene content against array number, log2 per standard deviation'),('Fig4d',pd.concat([lt.assign(panel='left'),pd.DataFrame(dict(panel='right',species_set=['finished genomes','new species'],arrays_without_mutS_or_mutL=[1.10,1.05],low=[.83,.73],high=[1.46,1.52]))]),'STR change rate per population phase, and arrays in species without mutS or mutL'),
 ('Fig7a',GR_,'Accessory families and genes without a known function against conserved families, 227 genera'),('Fig7b',pd.concat([GR_[GR_.cls=='Accessory'].assign(how='per base'),CA_[(CA_.cls=='Accessory')&(CA_.how=='composition')],CW.assign(how='same class')]),'The same ratio with base composition or gene class held equal'),('Fig7c',n7['SRC7']['c'],'Accessory against core genes in twelve species, clusters at 50% identity'),('Fig7d',n7['SRC7']['d'].rename(columns={False:'accessory',True:'core'}),'Share of repeat loci that vary between strains'),('Fig7e',n7['SRC7']['e'],'Share in accessory genes, percent'),
 (f"SFig{sn.index('repairgenes')+1}",RT[(RT.families_as_covariate=='no')&(RT.measure=='array number')],'All 74 genes against array number'),(f"SFig{sn.index('accessory')+1}ab",SPR,'Accessory against core genes by species, repeat type and clustering threshold'),(f"SFig{sn.index('accessory')+1}c",AF['byclass'][AF['byclass'].rep=='Array'],'Accessory against conserved families within gene classes'),(f"SFig{sn.index('accessory')+1}d",AF['var'],'Odds of variation, accessory against core genes')]
kf=lambda s:(s.startswith('S'),int(re.search(r'\d+',s)[0]),s); T_.sort(key=lambda x:kf(x[0])); assert len({t_[0] for t_ in T_})==len(T_); write(SDX,'Source Data. One sheet per figure panel; species values for Fig. 2a are in Supplementary Data 3.',T_); print(len(T_),[t_[0] for t_ in T_])
t9,S9=load(bk+'/'+os.path.basename(p9)); defs=pd.DataFrame([(sysof[g].replace('defence','defense'),g,Xg[g].mean(),Xn[g].mean(),'; '.join(names[i] for rx in (SUB.get(g) or [DEF[sysof[g]][g]]) for i in ixs(rx)) if g!='ruvC' else 'crossover junction endodeoxyribonuclease RuvC') for g in genes_],columns='group gene share_of_finished_genomes share_of_new_species product_names'.split())
S9=[(a,b,c) for a,b,c in S9 if a not in('Presence_regression','Gene_definitions')]+[('Presence_regression',RT,'Presence of 74 repair, recombination, uptake and exchange genes against repeat measures'),('Gene_definitions',defs,'Annotated product names used for each gene')]; write(p9,'Supplementary Data 9. DNA maintenance, uptake and exchange genes',S9)
t10,S10=load(bk+'/'+os.path.basename(p10)); gr=GC_.drop(columns='gi').assign(genome=Q.index[GC_.gi]); cs=VL.rename(columns={'case':'species'})[['species','k','unit','n','alleles','mean','prod','gene','switch','core','core50']].rename(columns=dict(k='unit_bp',n='strains',mean='mean_units',prod='product',core='core_at_80',core50='core_at_50',switch='difference_between_frames'))
S10+=[('Accessory_genera',GR_,'Repeats in accessory, unnamed and conserved families, 227 genera'),('Accessory_composition',CA_,'The same relative to coding length and to expected numbers, 851 genomes'),('Accessory_classes',AF['byclass'],'The same within gene classes'),('Accessory_species',SPR,'Accessory against core genes in twelve species'),('Accessory_genomes',gr,'Coding length and repeats per gene group in each genome'),('Accessory_loci',cs,'Repeat loci in genes of twelve species, with core or accessory status')]; write(p10,t10,S10); print([ (a,len(b)) for a,b,_ in S10[-6:]],defs.head(3).to_string())
