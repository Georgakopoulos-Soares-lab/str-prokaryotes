"""Collects what the raw reads show and writes the inputs of Supplementary Fig. 30 and Supplementary Data 20

A complete program: python 49_results_from_reads.py WORK_44 WORK_45 WORK_47 [data folder]
WORK_44, WORK_45: work folders of scripts 44 and 45; WORK_47: output folder of script 47. Writes figures/inputs/results_from_reads.npz and Supplementary Data 20. Run script 48 afterwards for the layout.
"""
import sys,os,pickle,collections,numpy as np,pandas as pd
from scipy import stats
REPO=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,REPO+'/figures'); from inputio import save
A44,A45,A47=sys.argv[1:4]; A=sys.argv[4] if len(sys.argv)>4 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); GENES=['Rv0678'][:0]+['mexB','pirA','mucA','mtrC','adeN','acrR','ompK36']; SP=dict(mexB='Pseudomonas aeruginosa',pirA='Pseudomonas aeruginosa',mucA='Pseudomonas aeruginosa',mtrC='Neisseria gonorrhoeae',adeN='Acinetobacter baumannii',acrR='Klebsiella pneumoniae',ompK36='Klebsiella pneumoniae')
USUAL=dict(mexB=5,pirA=5,mucA=5,mtrC=None,adeN=6,acrR=6,ompK36=12)
def wilson(k,n,z=1.96):
    if not n: return np.nan,np.nan
    p=k/n; c=(p+z*z/2/n)/(1+z*z/n); h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return max(0,c-h),min(1,c+h)
def mh(q,y,x,strata):   # as in script 43
    R=S=a1=a2=a3=0; N=E=0
    for _,g in q.groupby(strata):
        a,b,c,e=(g[x]&(g[y]==1)).sum(),(g[x]&(g[y]==0)).sum(),(~g[x]&(g[y]==1)).sum(),(~g[x]&(g[y]==0)).sum(); m=a+b+c+e
        if not (a+b)*(c+e): continue
        r,s,p,w=a*e/m,b*c/m,(a+e)/m,(b+c)/m; R+=r; S+=s; a1+=p*r; a2+=p*s+w*r; a3+=w*s; N+=m; E+=a+b
    if R==0 or S==0: return (np.inf if R>0 else np.nan,np.nan,np.nan,N,E)
    o=R/S; v=a1/(2*R*R)+a2/(2*R*S)+a3/(2*S*S); return o,o*np.exp(-1.96*v**.5),o*np.exp(1.96*v**.5),N,E
# 1 one isolate per lineage
d=pickle.load(open(A44+'/lineage_reads.pkl','rb')); r=[]
for (g,k,o),v in d.items():
    c=collections.Counter()
    for s,n in v[7].items(): c[len(s)]+=n
    t=sum(c.values()); r.append((g,SP[g],'changed' if k=='change' else 'usual',int(o),v[3],v[4],v[5],v[6],t,c[v[6]] if v[6] is not None else 0,'; '.join(f'{a}: {b}' for a,b in sorted(c.items())),(None if t<5 else c.most_common(1)[0][0]==v[6])))
L=pd.DataFrame(r,columns='gene species group lineage isolates_in_lineage assembly run length_in_assembly_bp reads_across reads_with_that_length reads_by_length confirmed'.split()); L['gene']=pd.Categorical(L.gene,GENES); L=L.sort_values(['gene','group','lineage']).reset_index(drop=True); L['gene']=L.gene.astype(str)
r=[]
for g in GENES:
    for k in ('changed','usual'): q=L[(L.gene==g)&(L.group==k)]; t=q[q.reads_across>=5]; r.append((g,k,len(q),int(q.run.notna().sum()),len(t),int((t.confirmed==True).sum()),int(t.reads_across.sum()),int(t.reads_with_that_length.sum())))
LS=pd.DataFrame(r,columns='gene group lineages with_a_run with_five_or_more_reads confirmed reads_across reads_with_that_length'.split()); print(LS.to_string())
# 2 porins in isolates without an assembly
n=pd.read_csv(A45+'/isolates_reads.csv.gz'); o=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','ompk35','isolates.csv.gz')); CP=['KPC','NDM','OXA-48-like','several']; cols=['carbapenemase','OmpK35','duplication','meropenem','imipenem','project']; n['set'],o['set']='reads only','assemblies'
n['duplication']=n.duplication.astype(bool); o['duplication']=o.duplication.astype(bool); both=pd.concat([o[cols+['set']],n[cols+['set']]]); rows=[]; tab=[]
for lab,q in (('Assemblies (Fig. 8c)',both[both['set']=='assemblies']),('Isolates with reads only',both[both['set']=='reads only']),('Both sets together',both)):
    for y in ('meropenem','imipenem'):
        z=q[q.carbapenemase.isin(CP)&(q.OmpK35!='unclear')&q[y].notna()]
        for t in (['carbapenemase'],['carbapenemase','OmpK35']): rows.append((lab,y,'carbapenemase type'+(' and OmpK35' if len(t)>1 else ''),*mh(z,y,'duplication',t+(['set'] if lab.startswith('Both') else []))))
PO=pd.DataFrame(rows,columns='Set Drug Compared_within_the_same Odds_ratio Lower_95 Upper_95 Isolates With_duplication'.split()); print(PO.round(2).to_string())
for c in CP+['none']:
    for s in ('intact','lost'):
        for u in (True,False): q=n[(n.carbapenemase==c)&(n.OmpK35==s)&(n.duplication==u)].meropenem.dropna(); k=int(q.sum()); tab.append((c,s,'duplication' if u else 'no duplication',k,len(q),*[100*x for x in (k/len(q) if len(q) else np.nan,*wilson(k,len(q)))]))
PT=pd.DataFrame(tab,columns='Carbapenemase OmpK35 ompK36 Resistant Tested Percent Lower_95 Upper_95'.split()); print(PT[PT.Tested>0].round(0).to_string()); print('unclear',(n.OmpK35=='unclear').sum(),'of',len(n))
# 3 P. aeruginosa
I=pd.read_csv(A47+'/isolates.csv.gz'); R=pd.read_csv(A47+'/repeats.csv'); T=pd.read_csv(A47+'/named.csv'); S=pd.read_excel(A+'/3_Supplementary_Data/Supplementary_Data_16_clinical_contractions.xlsx',sheet_name='P aeruginosa gene repeats').set_index('position'); R['losses_chronic_assemblies']=R.position.map(S.origins_of_loss_chronic_lung); R['losses_other_assemblies']=R.position.map(S.origins_of_loss_other); R['product']=R.position.map(S['product'])
G=[]
for g in ('mucA','pirA','mexB'):
    for s in ('cystic fibrosis','bronchiectasis or COPD','other infections','environment'): q=I[I.used&(I.source==s)&(I[g]>0)]; k=int((q[g]==4).sum()); G.append((g,s,k,len(q),k/len(q) if len(q) else np.nan,*wilson(k,len(q)),q[q[g]==4].bioproject.nunique()))
G=pd.DataFrame(G,columns='gene source isolates_with_loss isolates share low high projects'.split()); print(G.round(4).to_string()); rho=stats.spearmanr(R.losses_chronic,R.losses_chronic_assemblies); print('agreement of the two sets over repeats, Spearman %.2f p %.0e'%rho)
save(dict(L=L,LS=LS,PO=PO,PT=PT,R=R,T=T,G=G,n_isolates=I[I.used].source.value_counts().to_dict(),n_porin=len(n)),REPO+'/figures/inputs/results_from_reads.npz')
f=A+'/3_Supplementary_Data/Supplementary_Data_20_results_from_reads.xlsx'; B=[('Lineages',L,'One isolate per lineage, and 40 isolates with the usual length per gene: repeat length in the reads that span the repeat (Supplementary Fig. 30a,b)'),('Lineages summary',LS,'The same by gene'),('Porins in reads',n.drop(columns='set'),'K. pneumoniae isolates with recorded susceptibility and reads but no assembly: state of OmpK35 and OmpK36 from local assembly of the reads'),('Porins and meropenem',PT,'Isolates resistant to meropenem by carbapenemase type, state of OmpK35 and duplication; 95% Wilson intervals (Supplementary Fig. 30c)'),('Porins odds ratios',PO,'Mantel-Haenszel odds ratios for resistance with the duplication, in assemblies, in isolates with reads only, and together (Supplementary Fig. 30d)'),
 ('P aeruginosa isolates',I,'P. aeruginosa isolates with reads but no assembly: source, quality, and bases in the repeats of mucA, pirA and mexB (0, not readable)'),('P aeruginosa repeats',R,'Independent losses and gains of one base at 2,181 five-base G/C repeats within genes in these isolates, beside the losses in assemblies (Supplementary Fig. 30e,f)'),('P aeruginosa three genes',G,'Isolates that have lost a base in mucA, pirA or mexB, by source; 95% Wilson intervals (Supplementary Fig. 30g)'),('P aeruginosa tests',T,'Rank, projects and tests for the three genes')]
with pd.ExcelWriter(f,engine='openpyxl') as w:
    pd.DataFrame([['Sheet','Contents']]+[[a,c] for a,_,c in B]).to_excel(w,sheet_name='Contents',index=False,header=False)
    for a,t,_ in B: t.to_excel(w,sheet_name=a,index=False)
