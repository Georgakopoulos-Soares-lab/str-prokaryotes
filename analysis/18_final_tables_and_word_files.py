# Final numbering of figures and data sheets, and the Word files
# These are the analysis cells in the order they were run. Run 00_setup.py first, in the same Python session.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Finish the text edits, extend the data workbooks, and rename figures and sheets

import shutil,subprocess,re,openpyxl,sys,importlib,json
os.chdir(STR_WORK+'/results'); OUT=STR_WORK+'/results/ncomms'; FD=STR_WORK+'/results/figures_nc'; MS=W0+'/.cache/ms'
RF=pickle.load(open(W0+'/.cache/refs.pkl','rb'))
if '10.1038/ng1209' not in RF: RF['10.1038/ng1209']=v['10.1038/ng1209']; pickle.dump(RF,open(W0+'/.cache/refs.pkl','wb'))
b=open(MS+'/build.py').read()
if 'rocha=' not in b: b=b.replace("KEY=dict(","KEY=dict(rocha='10.1038/ng1209',",1).replace("J={","J={'Nature Genetics':'Nat. Genet.',",1); open(MS+'/build.py','w').write(b)
t=open(MS+'/main.md').read()
def rep(a,c):
    global t; assert t.count(a)==1,(t.count(a),a[:70]); t=t.replace(a,c)
rep('Pathway, not distance from the replication origin, determined which genes carry repeats. ','Repeat content of genes depended on their pathway, but little on their distance from the replication origin. ')
rep('after measuring how well draft assemblies recover each repeat class','correcting for losses in draft assemblies')
rep('we grouped 1,259 Gene Ontology processes into 43 pathways','we grouped 455 Gene Ontology processes into 43 pathways')
rep('We grouped 1,259 processes into 43 pathways by rules on process names (Supplementary Data 10); a gene could belong to several.','This gave 1,259 processes, of which 455 matched our rules on process names for 43 pathways (Supplementary Data 10). A gene could belong to several pathways.')
rep('and only 36% of genes had a Gene Ontology process.','and only 26% of genes were assigned to a pathway.')
rep('Such genes are enriched for less essential functions and collide head-on with the replication machinery. Different slippage on the two strands or weaker selection in these genes could explain the difference, and our data do not separate the two.','In *E. coli* and *Bacillus subtilis*, essential genes tend to be read along with replication[@rocha]. Weaker selection in the remaining genes, or different slippage on the two strands, could explain the difference, and our data do not separate the two.')
rep('on the main chromosome of the strain with the most variable loci.','on the main chromosome of the strain that carries the most variable loci.')
open(MS+'/main.md','w').write(t)
c=open(MS+'/check.md').read().replace('which cover 36% of genes','and the 43 pathways cover 26% of genes').replace('- Pathways rest on Gene Ontology terms, and','- Pathways rest on Gene Ontology terms, and')
c=c.replace('- Gene state was read','- The strand difference in A/T and G/C tracts is new to this version. It was corrected for base composition in 197 genomes only, and the literature on it was not searched.\n- Gene state was read') if 'strand difference' not in c else c; open(MS+'/check.md','w').write(c)
def book(fn,sheets,title):
    with pd.ExcelWriter(fn,engine='openpyxl') as w:
        pd.DataFrame({'Sheet':[s for s,_,_ in sheets],'Contents':[x for _,_,x in sheets],'Rows':[len(d) for _,d,_ in sheets]}).to_excel(w,sheet_name='Contents',index=False,startrow=2)
        for s,d,_ in sheets: d.to_excel(w,sheet_name=s,index=False)
        wb=w.book; wb['Contents']['A1']=title; wb['Contents']['A1'].font=openpyxl.styles.Font(name='Arial',bold=True); wb['Contents'].column_dimensions['A'].width=26; wb['Contents'].column_dimensions['B'].width=110
        for ws in wb.worksheets:
            if ws.title!='Contents': ws.freeze_panes='A2'
            if ws.max_row<20000:
                for row in ws.iter_rows():
                    for x in row:
                        if isinstance(x.value,str) and x.value.startswith('='): x.data_type='s'
def load(fn): x=pd.ExcelFile(fn); C=x.parse('Contents',header=2); ti=openpyxl.load_workbook(fn,read_only=True)['Contents']['A1'].value; C=C.set_index('Sheet').Contents; return ti,[(s,x.parse(s,keep_default_na=True),C[s]) for s in x.sheet_names if s!='Contents']
en=dict(obs='observed',exp='expected',name='pathway'); g2=pd.DataFrame([('GO:'+g,GON[g],'; '.join(PN[k] for k in PW.groups(GON[g]))) for g in g_all],columns=['process_id','process','pathways'])
EPx=EP.rename(columns=en); EGx=EG.rename(columns={**en,'name':'process'}); LPx=LP.rename(columns=dict(name='pathway',leading='share_codirectional',l_lo='share_lo',l_hi='share_hi')); LGx=LG.rename(columns=dict(name='process',leading='share_codirectional',l_lo='share_lo',l_hi='share_hi'))
STx=ST.rename(columns=dict(lag_lead='head_on_over_codirectional',lag_lead_fam='head_on_over_codirectional_same_family',late_early='late_over_early',late_early_fam='late_over_early_same_family')); SCx=SC_.rename(columns=dict(lag_lead='head_on_over_codirectional'))
PAx=PA.rename(columns={**en,'plain':'ratio','adjusted':'ratio_same_position_and_strand'}); WIx=WI.rename(columns=dict(name='pathway',ratio='late_over_early'))
ccn=dict(b='effect_finished',se='se_finished',p='p_finished',b_new='effect_new',bc='effect_combined',sec='se_combined',infl='inflation',pc='p_combined',qc='q_inflation_corrected'); CPx=CP2.rename(columns={**ccn,'name':'pathway'}); CGx=CG2.rename(columns={**ccn,'name':'process'})
RCn={0:'A/T tract',1:'G/C tract',2:'2 or 4 bp unit',3:'3 bp unit',4:'5, 7 or 8 bp unit',5:'6 or 9 bp unit'}
MPx=MAPS.assign(locus=[f'{int(x)&0xFFFFFFFFFFFFFFFF:016x}' for x in MAPS.key],repeat_class=MAPS.c.map(RCn)).merge(OT[['species','assembly']],on='species').rename(columns={'pos':'position','d':'distance_from_origin','right':'right_arm','ins':'in_gene','alleles':'distinct_lengths','switch':'difference_between_frames','top':'share_of_commonest','prod':'product','var':'variable'})[['species','assembly','locus','position','distance_from_origin','right_arm','repeat_class','in_gene','variable','distinct_lengths','share_of_commonest','difference_between_frames','product','gene']]
SDD=OUT+'/supplementary_data/'; f=lambda i:glob.glob(f'{SDD}Supplementary_Data_{i}_*')[0]
if len(pd.ExcelFile(f(10)).sheet_names)<12:
    ti,S=load(f(10)); S+=[('Pathways',EPx,'Repeats in 43 pathways, by repeat type'),('Processes_by_type',EGx,'Repeats in single Gene Ontology processes, by repeat type; q is given where at least 10 repeats were expected'),('Pathway_rules',pd.DataFrame(PW.PATH,columns=['pathway','pattern']),'Rules that assign Gene Ontology process names to pathways'),('Process_to_pathway',g2,'The 1,259 processes and the pathways they fall in'),('Pathway_position',LPx,'Genes of each pathway in the late over the early replicating third, and share read along with replication'),('Process_position',LGx,'The same for single processes with at least 1,000 genes'),('Pathway_adjusted',PAx,'Repeats in pathways with chromosome position and strand held equal'),('Within_pathway',WIx,'Repeats in late over early genes of the same pathway'),('Strand',STx,'Repeats in head-on over co-directional genes, and late over early, also with gene family held equal'),('Strand_composition',SCx,'Head-on over co-directional genes relative to base composition, 197 chromosomes')]; book(f(10),S,ti)
    ti,S=load(f(11)); S+=[('Locus_positions',MPx[MPx.variable],'Variable loci on one chromosome per species, with distance from the origin (0) to the terminus (1)'),('Position_test',per.rename(columns=dict(right='share_on_right_arm')),'Distance from the origin of variable against stable loci, Mann-Whitney test'),('Reference_chromosomes',OT,'Chromosome used per species, with origin and terminus'),('Pathways',PC.rename(columns=en),'Variable and switched loci by pathway, twelve species combined')]; book(f(11),S,ti)
    ti,S=load(f(12)); S+=[('Pathway_content',CPx,'Annotated families per pathway against array number and units per array, between species'),('Process_content',CGx,'The same for single Gene Ontology processes')]; book(f(12),S,ti)
    ti,S=load(f(14)); S=[(a,d,x.replace('Supplementary Fig. 9e','Supplementary Fig. 10e')) for a,d,x in S]; book(f(14),S,ti)
ti,S=load(OUT+'/Source_Data.xlsx')
if 'Fig9e' not in [s[0] for s in S]:
    RN={'Fig5e':'Fig6d','Fig5f':'Fig6e','SFig9b':'SFig10b','SFig9d':'SFig10d','SFig9e':'SFig10e',**{s[0]:f"Fig{int(s[0][3])+1}{s[0][4:]}" for s in S if re.match(r'Fig[678]',s[0])}}; S=[(RN.get(a,a),d,x) for a,d,x in S]
    S+=[('Fig6a',EPx,'Repeats in 43 pathways relative to coding length'),('Fig6b',LPx,'Genes of each pathway in the late over the early third'),('Fig6c',pd.concat([STx.iloc[:,:5].assign(control='per coding base, 2,244 chromosomes'),SCx.assign(control=SCx.control+', 197 chromosomes')]),'Repeats in head-on over co-directional genes'),('Fig6f',MPx[MPx.variable],'Variable loci on one chromosome per species'),('SFig9a',PAx,'Repeats in pathways before and after holding position and strand equal'),('SFig9b',CPx[CPx.outcome=='number'],'Pathway content against array number')]
    key=lambda s:(s[0].startswith('S'),int(re.search(r'\d+',s[0]).group()),s[0]); S=sorted(S,key=key); book(OUT+'/Source_Data.xlsx',S,ti)
print([s[0] for s in S],ti); print({i:pd.ExcelFile(f(i)).sheet_names for i in (10,11,12)})
FG=OUT+'/figures/'
for x in ('pdf','png'):
    if not os.path.exists(f'{FG}Figure_9_repair_loss.{x}'):
        for a,b_ in (('Figure_8_repair_loss','Figure_9_repair_loss'),('Figure_7_number_and_units','Figure_8_number_and_units'),('Figure_6_case_studies','Figure_7_case_studies'),('Supplementary_Figure_9_evolution_details','Supplementary_Figure_10_evolution_details')): os.rename(FG+a+'.'+x,FG+b_+'.'+x)
        os.remove(FG+'Figure_5_where_repeats_sit.'+x)
    for a in ('Figure_5_repeats_in_genes','Figure_6_pathways_origin','Supplementary_Figure_9_pathways'): shutil.copy(f'{FD}/{a}.{x}',FG)
print(sorted(os.listdir(FG)))


# ---- Second round: KEGG, restriction systems, essential genes and raw reads

rep("In type III systems, which switch gene expression through their methylase[@phasevar], frame-shifting repeats were enriched in the methylase (2.0, 1.2–2.7) but not in the nuclease (0.80, 0.45–1.27).","Evidence was weaker for type III systems, which switch gene expression through their methylase[@phasevar]. Frame-shifting repeats were enriched in the methylase (2.0, 1.2–2.7) only when genomes with many repeats were down-weighted; raw counts showed no excess (0.89).")
open(MS+'/main.md','w').write(t)
import shutil,openpyxl
s=[c for c in CC if 'def book(fn,sheets,title)' in c][-1]; exec(s[s.index('def book(fn,sheets,title)'):s.index("en=dict(obs='observed'")],globals()); s=[c for c in CC if 'def build_all():' in c and 'Supplementary Figs. 1–10' in c][-1]; s_b=s
OUT=STR_WORK+'/results/ncomms'; SDD=OUT+'/supplementary_data/'; f=lambda i:glob.glob(f'{SDD}Supplementary_Data_{i}_*')[0]
en=dict(obs='observed',exp='expected',name='pathway'); ccn=dict(b='effect_finished',se='se_finished',p='p_finished',b_new='effect_new',bc='effect_combined',sec='se_combined',infl='inflation',pc='p_combined',qc='q_inflation_corrected')
EKx=EK.rename(columns=en); LKx=LK.rename(columns=dict(name='pathway',leading='share_codirectional',l_lo='share_lo',l_hi='share_hi')); CKx=CK.rename(columns={**ccn,'name':'pathway'}); P2Kx=pd.DataFrame([(plist[p],'; '.join(k),int(fc[p])) for p,k in P2K.items()],columns=['product','kegg_groups','genes_in_panel']).sort_values('genes_in_panel',ascending=False); EXx=pd.DataFrame([(n,k,e,k and e/k) for n,(e,k) in PE.items() if k>=3],columns=['product','species_with_product','species_where_essential','share']).sort_values('share',ascending=False)
OKx=m[['asm','ori','L','dd']] if 'dd' in getattr(m,'columns',[]) else None
AG_,mm2=pickle.load(open(N+'/db/agree.pkl','rb')); mm2=mm2.rename(columns=dict(asm='assembly',dd='distance_as_share_of_chromosome'))
VX=V_.assign(locus=[f'{int(x)&0xFFFFFFFFFFFFFFFF:016x}' for x in V_.key]).rename(columns={'case':'species','asm':'assembly','cls':'repeat_class','ln':'length_in_assembly','n':'spanning_reads','mode':'commonest_length_in_reads','top_share':'share_of_commonest','sw':'switched'})[['species','assembly','locus','repeat_class','length_in_assembly','spanning_reads','commonest_length_in_reads','share_of_commonest','agree','switched']]
COVx=cov.rename(columns=dict(case='species',asm='assembly',cov='coverage_read',mb='megabytes_read')); ti,S=load(f(10))
if 'KEGG_pathways' not in [a for a,_,_ in S]:
    S+=[('KEGG_pathways',EKx,'Repeats in 136 KEGG pathways and protein classes'),('KEGG_position',LKx,'Genes of each KEGG pathway in the late over the early replicating third'),('KEGG_products',P2Kx,'KEGG groups given to product names'),('Restriction_systems',RM.rename(columns=en).rename(columns=dict(group='subunit')),'Repeats in restriction-system subunits, toxin–antitoxin and CRISPR genes'),('Essential_products',EXx,'Products found in at least three of 28 species with essential-gene data'),('Essential_repeats',en_.rename(columns=en).rename(columns=dict(pathway='genes')),'Repeats in often, sometimes and rarely essential genes'),('Essential_strand',ES,'Head-on over co-directional genes by essentiality'),('Origin_check',mm2,'Distance between our origin and the nearest DoriC origin'),('Position_DoriC',LPa.rename(columns=dict(name='pathway')),'Pathway position on chromosomes whose origin agrees with DoriC'),('Strand_DoriC',STa.rename(columns=dict(lag_lead='head_on_over_codirectional',lag_lead_fam='head_on_over_codirectional_same_family',late_early='late_over_early',late_early_fam='late_over_early_same_family')),'Strand and position ratios on the same chromosomes')]; book(f(10),S,ti)
    ti,S=load(f(11)); S+=[('Read_runs',COVx,'Sequencing runs used to check tract lengths'),('Read_check',VX,'Variable loci: length in assembly and in reads'),('Private_lengths',MHr.rename(columns=dict(cls='repeat',long_only_over_short='long_reads_only_over_short_reads')),'Tract lengths found in one genome only, by type of reads')]; book(f(11),S,ti)
    ti,S=load(f(12)); S+=[('KEGG_content',CKx,'Annotated families per KEGG pathway against array number and units per array')]; book(f(12),S,ti)
    ti,S=load(f(14)); S=[(a,d,x.replace('Supplementary Fig. 10e','Supplementary Fig. 12e')) for a,d,x in S]; book(f(14),S,ti)
    ti,S=load(OUT+'/Source_Data.xlsx'); S=[(a.replace('SFig10','SFig12'),d,x) for a,d,x in S]; S+=[('Fig5e',RM[RM.group.isin(gn)].rename(columns=en).rename(columns=dict(group='subunit')),'Repeats in subunits of restriction systems'),('SFig10a',EKx,'Repeats in KEGG pathways'),('SFig10b',CKx[(CKx.outcome=='number')&CKx.replicated],'KEGG pathway content against array number'),('SFig10c',ES,'Head-on over co-directional genes by essentiality'),('SFig10d',LP0[['name','late_early']].merge(LPa[['name','late_early']],on='name',suffixes=('_all','_agreeing')),'Pathway position on all chromosomes and on those that agree with DoriC'),('SFig11ab',VX,'Tract lengths in assembly and reads'),('SFig11c',MHr,'Private tract lengths by type of reads')]; key=lambda s:(s[0].startswith('S'),int(re.search(r'\d+',s[0]).group()),s[0]); S=sorted(S,key=key); book(OUT+'/Source_Data.xlsx',S,ti)
FGD=OUT+'/figures/'
for x in ('pdf','png'):
    a=f'{FGD}Supplementary_Figure_10_evolution_details.{x}'
    if os.path.exists(a): os.rename(a,a.replace('_10_','_12_'))
    for q_ in ('Figure_5_repeats_in_genes','Supplementary_Figure_10_kegg_essential','Supplementary_Figure_11_raw_reads'): shutil.copy(f'figures_nc/{q_}.{x}',FGD)
s=s_b[:s_b.index('# code package')].replace('Supplementary Figs. 1–10','Supplementary Figs. 1–12').replace("zenodo_traits rocha'","zenodo_traits rocha kegg deg doric dnax phasevar ena'"); exec(s,globals())
print(sorted(os.listdir(FGD))[::2]); print([a for a,_,_ in S])

