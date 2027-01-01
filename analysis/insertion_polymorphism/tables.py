# Tables, counts and figure data of the comparison within species, from the results saved by the other scripts. See README.md.
# Steps that drew the figure are left out; the figure script is figures/scripts/Supplementary_Figure_36_insertion_polymorphism.py.

# ---- step 1
import os,sys,pickle,glob,subprocess
import numpy as np,pandas as pd
CSW=os.environ['WORKDIR']; W=CSW+'/.cache'; SRC=CSW+'/src'; OUT=CSW+'/out'; PD=OUT+'/panel_data'
Q=pickle.load(open(W+'/results.pk','rb')); RN,PL,DT,FO=pickle.load(open(W+'/final_sr.pk','rb'))
for k,v in Q.items():
    print('##',k,type(v).__name__, getattr(v,'shape',''))
    if hasattr(v,'head'): print(v.head(3).to_string()[:1500])
    else: print(str(v)[:300])
for n,v in (('RN',RN),('PL',PL),('DT',DT),('FO',FO)): print('##',n,v.shape); print(v.head(2).to_string()[:1200])
m=pickle.load(open(W+'/moves.pk','rb')); print(type(m), getattr(m,'shape',''), str(m.head(3).to_string() if hasattr(m,'head') else m)[:1500])
import matplotlib,Bio,pysam; print(sys.version.split()[0],np.__version__,pd.__version__,matplotlib.__version__,Bio.__version__,pysam.__version__)
try:
    import openpyxl; print('openpyxl',openpyxl.__version__)
except ImportError as e: print(e)

# ---- step 2
import gzip,re,collections
sys.path.insert(0,SRC); import merge,calls
print(inspect.signature(calls.mashd) if 'inspect' in globals() else open(SRC+'/calls.py').read()[:900])
LT,AR,AV,CO,LA=[Q[k] for k in ('LT','AR','AV','CO','LA')]
f=PL[~PL.rt]; c=f[f.occupied+f['empty']>=2]; p=c[(c.occupied>0)&(c['empty']>0)]
def vs(d): d=d[d.occupied+d['empty']>=2]; return ((d.occupied>0)&(d['empty']>0)).sum(),len(d)
print('LA',vs(LA[~LA.rt.astype(bool)]),'CO',vs(CO))
L=LT[LT.mash<=.1]; ls=L[L.call.isin(['occupied','empty'])].drop_duplicates(['sp','locus','biosample','call']).groupby(['sp','locus']).agg(n=('biosample','nunique'),k=('call','nunique')); print('LR',(ls[ls.n>=2].k==2).sum(),(ls.n>=2).sum())
o=L[L.call=='occupied']; ps=o.groupby('biosample').locus.nunique(); print('per strain',ps.describe().to_dict())
big=p[p.occupied+p['empty']>=8]; ch=p[p.changes.notna()]
print(ch.changes.value_counts().sort_index().to_dict())
X=pd.read_csv(PD+'/aponinum_copies_with_shared_ends.csv',keep_default_na=False); Y=pd.read_csv(PD+'/panel_d_aponinum_sites.csv',keep_default_na=False)
G={}
for a in X.assembly.unique(): G[a]={x.split('\n',1)[0]:x.split('\n',1)[1].replace('\n','').upper() for x in gzip.open(f'{W}/asm/{a}.fa.gz','rt').read().split('>')[1:]}
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
nm=dict(zip(X.assembly,X.strain)); J=[]
for r in X[X.direct_repeat.str.len()>=7].itertuples():
    t=len(r.direct_repeat); L20=r.left_flank[-(t+14):-t]; R20=r.right_flank[t:t+14]
    for a,g in G.items():
        if a==r.assembly: continue
        for q0 in g.values():
            for q in (q0,rc(q0)):
                for m in re.finditer(L20+'(.{0,15})'+R20,q): J.append((r.strain,r.gene,r.direct_repeat,r.length,r.left_flank,r.right_flank,r.sequence[:12],r.sequence[-12:],nm[a],m.group(1),q[m.start():m.end()]))
J=pd.DataFrame(J,columns='strain gene direct_repeat length left_flank right_flank element_start element_end empty_strain between empty_sequence'.split()); J['one_copy']=J.between==J.direct_repeat
print(len(J),J.gene.nunique(),J.one_copy.value_counts().to_dict()); print(J.drop_duplicates('gene')[['strain','gene','direct_repeat','empty_strain','between','empty_sequence']].to_string())
print(AV.sort_values(['different_counts','lineages'],ascending=False).head(14).to_string())
print(Y[Y.variable.astype(str)=='True'].drop_duplicates('locus')[['locus','left_gene','right_gene','direct_repeat']].to_string())
mv=[{k:v for k,v in z.items() if k not in('x','y')} for z in m] if isinstance(m,list) else None; m=pickle.load(open(W+'/moves.pk','rb')); print(m[0].keys()); print(open(SRC+'/moves.py').read()[-1800:])

# ---- step 3
cs=set(CO.sp); print('family in control species',vs(LA[~LA.rt.astype(bool)&LA.sp.isin(cs)]))
g1=J[(J.gene!='')&J.one_copy]; print('copies with gene whose empty site keeps exactly one repeat copy',g1.gene.nunique(),'of',X[(X.gene!='')&X.direct_repeat.str.len().between(7,8)].shape[0],'; any empty strain found',J[J.gene!=''].gene.nunique())
print(g1.drop_duplicates('gene')[['strain','gene','direct_repeat','length','left_flank','right_flank','empty_strain','empty_sequence']].to_string())
fam=vs(LA[~LA.rt.astype(bool)&LA.sp.isin(cs)])
def wil(k,n,z=1.96):
    p0=k/n; d=1+z*z/n; m=(p0+z*z/2/n)/d; h=z*np.sqrt(p0*(1-p0)/n+z*z/4/n/n)/d; return 100*(m-h),100*(m+h)
# loci without a reverse transcriptase beside them and with a call in at least two samples: 601 with short reads, 331 with long reads
B=pd.DataFrame([('TIGR02436 loci, assemblies',*fam),('Control genes, assemblies',*vs(CO)),('TIGR02436 loci, short reads',239,601),('TIGR02436 loci, long reads',79,331)],columns=['set','variable','loci'])
B['percent']=100*B.variable/B.loci; B[['low95','high95']]=[wil(k,n) for k,n in zip(B.variable,B.loci)]; print(B)
B.to_csv(PD+'/panel_b_share_variable.csv',index=False)
C=big.assign(occupied_share=big.occupied/(big.occupied+big['empty']))[['sp','locus','left_gene','right_gene','occupied','empty','occupied_share']]; C.to_csv(PD+'/panel_c_occupied_share.csv',index=False)
E=g1.drop_duplicates('gene'); E.to_csv(PD+'/panel_e_junction_sequences.csv',index=False)
sel=AV[AV.different_counts>=4].sort_values('different_counts',ascending=False); 
A2=AR[AR.copies>=3].merge(sel[['sp','locus','side','unit']],on=['sp','locus','side','unit']).groupby(['sp','locus','side','unit','lineage']).copies.median().reset_index()
F=A2.groupby(['sp','locus','side','unit']).agg(lineages=('lineage','size'),counts=('copies','nunique'),lo=('copies','min'),hi=('copies','max')).reset_index().sort_values(['counts','hi'],ascending=False); print(F.head(16).to_string()); 
Gs=ps.rename('loci_with_complete_element').rename_axis('biosample').reset_index().merge(o.drop_duplicates('biosample')[['biosample','sp']]); Gs.to_csv(PD+'/panel_g_elements_per_strain.csv',index=False)
Hh=ch[['sp','locus','occupied','empty','n_lineages','changes','gains_min','gains_max']]; Hh.to_csv(PD+'/panel_h_changes.csv',index=False)
A2.to_csv(PD+'/panel_f_all_variable_arms.csv',index=False)
d=pickle.load(open(W+'/catalogue/Cyanobacterium_aponinum.pk','rb')); print(type(d['mash']), str(d['mash'])[:300])

# ---- step 5
# one count per lineage: the first assembly's, so every point is an observed count
A2=AR[AR.copies>=3].merge(sel[['sp','locus','side','unit']],on=['sp','locus','side','unit']).groupby(['sp','locus','side','unit','lineage']).copies.first().reset_index()
F=A2.groupby(['sp','locus','side','unit']).agg(lineages=('lineage','size'),counts=('copies','nunique'),lo=('copies','min'),hi=('copies','max')).reset_index().sort_values(['counts','hi'],ascending=False); print(F.head(12).to_string())
A2.to_csv(PD+'/panel_f_all_variable_arms.csv',index=False)
S=E.drop_duplicates('left_flank'); S=S[S.length.between(525,546)]; pick=S[S.gene.isin(['VKI22_RS02170','H6G11_RS12700','CSQ80_RS06040','WEU38_RS12440'])]; print(len(S),S[['strain','gene','direct_repeat']].values.tolist())


# ---- step 6
w={}
Ld=merge.loci(d)
for k,l in enumerate(Ld):
    for i in l['sites']:
        s=d['sites'][i]; w[s['copy']['lt']]=k
        for a,g in s['geno'].items():
            if g.get('lt'): w[g['lt']]=k
E['locus']=E.gene.map(w); print('sites with clean one-copy empty',E.locus.nunique(), sorted(E.locus.dropna().unique()),'of variable w repeat',V[V.direct_repeat!=''].locus.nunique()); E.to_csv(PD+'/panel_h_junction_sequences.csv',index=False)
MV=pd.DataFrame([dict(species=z['sp'],locus_1=z['P'],locus_2=z['Q'],gene_1=z['x']['lt'],gene_2=z['y']['lt'],assembly_1=z['x']['acc'],assembly_2=z['y']['acc'],identity=z['pid'],aligned_bp=z['n'],flank_overhang=','.join(map(str,z['fl'])),same_genome=bool(set(z['A'])&set(z['B']))) for z in m])
MV['unrelated_flanks']=[max(z['fl'])<=60 for z in m]; print(len(MV),MV.unrelated_flanks.sum(),MV[MV.unrelated_flanks].species.nunique(),MV[MV.unrelated_flanks&(MV.identity>=99)].groupby('species').size().to_dict(),MV[MV.unrelated_flanks&(MV.identity>=95)].species.nunique()); print(len(MV[(MV.unrelated_flanks)&(MV.identity>=99)]),(MV.identity>=99).sum(),(MV.identity>=95).sum())
# rename panel files to the letters of the figure
import shutil
for a_,b_ in {'panel_h_changes.csv':'panel_d_changes.csv','panel_g_elements_per_strain.csv':'panel_e_elements_per_strain.csv','panel_d_aponinum_sites.csv':'panel_g_aponinum_sites.csv'}.items(): shutil.copy(PD+'/'+a_,PD+'/'+b_); os.remove(PD+'/'+a_)
os.remove(PD+'/panel_e_junction_sequences.csv'); print(sorted(os.listdir(PD)))

# ---- step 7
st=DT[DT.source=='assembly'].set_index(['sp','locus','strain']).call.to_dict()
def rec(z):
    A,Bb=set(z['A']),set(z['B']); n=[]
    for a in A:
        for b in Bb:
            if a!=b and st.get((z['sp'],z['Q'],a))=='empty' and st.get((z['sp'],z['P'],b))=='empty': n.append((a,b))
    return n
q=[rec(z) for z in m]; MV['strain_pairs_each_empty_at_the_other_site']=[len(x) for x in q]; MV['example_pair']=[' / '.join(x[0]) if x else '' for x in q]
H1=MV[MV.unrelated_flanks&(MV.strain_pairs_each_empty_at_the_other_site>0)]
for t in (90,95,99): h2=H1[H1.identity>=t]; print(t,h2.drop_duplicates(['species','locus_1','locus_2']).groupby('species').size().to_dict())
print(H1.sort_values('identity',ascending=False).head(12)[['species','locus_1','locus_2','identity','aligned_bp','example_pair','strain_pairs_each_empty_at_the_other_site']].to_string())
# distinct strain pairs at >=99
print('strain pairs >=99:',len({frozenset(y) for z,x in zip(m,q) if z['pid']>=99 and max(z['fl'])<=60 for y in x}), 'loci', len({k for z,x in zip(m,q) if x and z['pid']>=99 and max(z['fl'])<=60 and z['sp'].endswith('aponinum') for k in (z['P'],z['Q'])}))
jobs=pd.read_csv(W+'/sr_jobs3.tsv',sep='\t',header=None); print(jobs.head(2).to_string()); lj=pd.read_csv(W+'/lr_jobs3.tsv',sep='\t',header=None); print(lj.head(2).to_string()); print(R.columns.tolist() if hasattr(globals().get('R'),'columns') else '')
print(FO.to_string()[:900])
for c_ in ('minimap2 --version','samtools --version | head -1','blastn -version | head -1','mash --version','fastq-dump --version'): print(c_,subprocess.run(c_,shell=True,capture_output=True,text=True).stdout.strip()[:80])

# ---- step 8
from openpyxl import Workbook; from openpyxl.styles import Font,PatternFill,Alignment; from openpyxl.utils import get_column_letter
UR=dict(zip(X.assembly,X.strain))
PLx=PL.assign(state=np.where(PL.rt,'next to reverse transcriptase, excluded',np.where((PL.occupied>0)&(PL['empty']>0),'variable',np.where(PL.occupied+PL['empty']>=2,'same in all strains called','fewer than two strains called'))),occupied_share=(PL.occupied/(PL.occupied+PL['empty']).replace(0,np.nan)).round(3)).drop(columns=['rt'])
PLx=PLx.rename(columns=dict(sp='species',entries='catalogue_entries',acc='example_assembly',n_lineages='strains_examined',occupied='strains_occupied',empty='strains_empty',reads_occupied='strains_occupied_in_short_reads',reads_empty='strains_empty_in_short_reads',mixed='strains_mixed',med_occ='median_reads_over_both_edges',med_emp='median_reads_over_empty_site',closest_pair='closest_occupied_empty_pair_mash',max_dist='largest_mash',changes='fewest_changes',gains_min='fewest_gains',gains_max='most_gains'))
lrs=ls.reset_index().merge(L.assign(o_=L.call=='occupied',e_=L.call=='empty').groupby(['sp','locus']).agg(o=('o_','sum'),e=('e_','sum'),mol=('full','sum')).reset_index()); PLx=PLx.merge(lrs[['sp','locus','o','e','mol']].rename(columns=dict(sp='species',o='long_read_runs_occupied',e='long_read_runs_empty',mol='molecules_with_complete_element')),how='left',on=['species','locus'])
read=set(RN.run); allj=[(r[0],r[1],r[3]) for r in jobs.itertuples(index=False)]; rs=RN.set_index('run'); rows=[]
for s,a,pf in allj:
    rows.append((s,a,'ILLUMINA' if not isinstance(pf,str) else pf,'short reads',rs.status.get(a,'could not be read') if a in read else 'could not be read',rs.mash.get(a)))
lm=Q['LM']; 
for r in lj.itertuples(index=False): rows.append((r[0],r[1],Q['PLAT'].get(r[1],r[3]),'long reads','could not be read' if r[1] not in lm else 'used' if lm[r[1]]<=.1 else 'another species, excluded',lm.get(r[1])))
RU=pd.DataFrame(rows,columns='species run platform analysis status mash_to_nearest_assembly'.split()); RU['status']=RU.status.replace({x:'another species, excluded' for x in RU.status.unique() if str(x).startswith('not this')}); RT0=pd.read_pickle(W+'/runs.pkl').drop_duplicates('acc').set_index('acc'); RU['biosample']=RU.run.map(RT0.biosample); RU['bioproject']=RU.run.map(RT0.bioproject)
print(RU.groupby(['analysis','status']).size()); print('duplicates',RU.run.duplicated().sum())
LTx=LT[(LT.full>0)|(LT['empty']>0)].rename(columns=dict(sp='species',full='molecules_with_complete_element',empty='molecules_with_empty_site',left='median_left_arm_bp',right='median_right_arm_bp',gene='median_gene_bp',exp_left='catalogue_left_arm_bp',exp_right='catalogue_right_arm_bp',mash='mash_to_nearest_assembly',array_left='molecules_array_left',array_right='molecules_array_right',array_both='molecules_array_both')).drop(columns=['own_window'])
SH=[('Loci',PLx,'One row per site; strains are groups of near-identical genomes (Mash distance up to 0.001).'),
('Calls',DT.rename(columns=dict(sp='species',strain='assembly_or_run',lineage='strain_group')),'State of each site in each assembly or Illumina run.'),
('Runs',RU,'Every sequencing run tried, and whether it was used.'),
('Long_reads',LTx,'HiFi, other PacBio (PACBIO_SMRT) and Nanopore: molecules that hold the complete element or the empty site.'),
('Arm_repeats',AV.rename(columns=dict(sp='species',lineages='strains',all_counts='counts_in_each_assembly')),'Arms with the same 5 to 9 bp unit (three or more perfect copies) in at least two strains.'),
('C_aponinum_sites',Y,'State of each site with the shared element ends in twelve strains, by source.'),
('C_aponinum_copies',X,'Every copy with both shared ends within 1.3 kb, with its direct repeat and edges.'),
('C_aponinum_junctions',E,'Copies whose empty site in another strain keeps exactly one copy of the repeat.'),
('Similar_elements',MV,'Pairs of elements at different sites that align over the gene at 90% identity or more. unrelated_flanks: the alignment ends within 60 bp of the neighboring genes.'),
('Controls',CO.rename(columns=dict(sp='species',occupied='strains_occupied',empty='strains_empty')),'Control genes of similar length in the same species, same test.'),
('Unconfirmed_new_sites',FO.rename(columns=dict(sp='species')),'Places suggested by read pairs alone. Not confirmed.')]
wb=Workbook(); ws=wb.active; ws.title='README'
for i,t in enumerate([['TIGR02436 insertion polymorphism from assemblies and raw reads'],['Definitions and methods are in Insertion_polymorphism_report.md.'],[],['Sheet','Rows','What it holds']]+[[n,len(x),t] for n,x,t in SH],1):
    for j,v in enumerate(t,1): ws.cell(i,j,v).font=Font(name='Arial',size=10,bold=i in(1,4))
ws.column_dimensions['A'].width=26; ws.column_dimensions['C'].width=120
def cv(v):
    if v is None or v is pd.NA: return None
    if isinstance(v,(bool,np.bool_)): return 'yes' if v else 'no'
    if isinstance(v,(int,np.integer)): return int(v)
    if isinstance(v,(float,np.floating)): return None if not np.isfinite(v) else round(float(v),5)
    return str(v)
for n,x,t in SH:
    ws=wb.create_sheet(n); ws.append(list(x.columns))
    for r in x.itertuples(index=False,name=None): ws.append([cv(v) for v in r])
    for j,c0 in enumerate(ws[1],1): c0.font=Font(name='Arial',size=10,bold=True,color='FFFFFF'); c0.fill=PatternFill('solid',fgColor='3B2F63'); ws.column_dimensions[get_column_letter(j)].width=min(45,max(12,len(str(c0.value))+2, int(x.iloc[:200,j-1].astype(str).str.len().quantile(.9))+2 if len(x) else 12))
    ws.freeze_panes='C2'; ws.auto_filter.ref=ws.dimensions
wb.save(OUT+'/Tables_insertion_polymorphism.xlsx'); z=openpyxl.load_workbook(OUT+'/Tables_insertion_polymorphism.xlsx',read_only=True); print({s.title:(s.max_row,s.max_column) for s in z}, os.path.getsize(OUT+'/Tables_insertion_polymorphism.xlsx')/1e6)
print(PLx.state.value_counts().to_dict()); 
# platform counts used in long reads
print(RU[(RU.analysis=='long reads')].groupby(['platform','status']).size())
fl=PLx[PLx.state=='variable'].groupby('species').size().sort_values(ascending=False); print(fl.head(12).to_dict())
