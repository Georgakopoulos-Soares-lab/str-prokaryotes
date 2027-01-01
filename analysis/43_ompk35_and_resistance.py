"""Does the ompK36 duplication go with resistance once loss of OmpK35 is accounted for? (Fig. 8b,c, Supplementary Table 5, Supplementary Data 19)

A complete program: python 43_ompk35_and_resistance.py [data folder] [output folder]
It reads data/ompk35/isolates.csv.gz and distances.npz, which script 42 makes from the public assemblies. Half a minute.
Without an output folder it writes to new_results/ompk35.
"""
import os,sys,numpy as np,pandas as pd
from scipy import stats
A=sys.argv[1] if len(sys.argv)>1 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); OUT=sys.argv[2] if len(sys.argv)>2 else 'new_results/ompk35'; os.makedirs(OUT,exist_ok=True); IN=A+'/7_Intermediate_files/ompk35/'
if len(sys.argv)<2: IN=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','ompk35','')   # copy in this repository
d=pd.read_csv(IN+'isolates.csv.gz').set_index('assembly'); z=np.load(IN+'distances.npz'); assert list(z['assembly'])==list(d.index)
n=len(d); D=np.zeros((n,n),np.float32); D[np.triu_indices(n,1)]=z['upper']; D+=D.T; np.fill_diagonal(D,9)
d['lost']=d.OmpK35=='lost'; d['group']=d.cluster.fillna(pd.Series(d.index,index=d.index))
CP=['KPC','NDM','OXA-48-like','several']; DRUGS=['meropenem','imipenem','cefepime','ceftazidime','trimethoprim_sulfamethoxazole','amikacin','gentamicin']; LAB={'trimethoprim_sulfamethoxazole':'Trimethoprim–sulfamethoxazole'}
T1,T2=['carbapenemase'],['carbapenemase','OmpK35']
fm=lambda v:f'{v:.0f}' if v>=9.5 else f'{v:.1f}'
def mh(q,y,x,strata):   # Mantel-Haenszel odds ratio, 95% interval (Robins-Breslow-Greenland), isolates in informative strata, those with x
    R=S=a1=a2=a3=0; N=E=0
    for _,g in q.groupby(strata):
        a,b,c,e=(g[x]&(g[y]==1)).sum(),(g[x]&(g[y]==0)).sum(),(~g[x]&(g[y]==1)).sum(),(~g[x]&(g[y]==0)).sum(); m=a+b+c+e
        if not (a+b)*(c+e): continue
        r,s,p,w=a*e/m,b*c/m,(a+e)/m,(b+c)/m; R+=r; S+=s; a1+=p*r; a2+=p*s+w*r; a3+=w*s; N+=m; E+=a+b
    if R==0 or S==0: return (np.inf if R>0 else np.nan,np.nan,np.nan,N,E)
    o=R/S; v=a1/(2*R*R)+a2/(2*R*S)+a3/(2*S*S); return o,o*np.exp(-1.96*v**.5),o*np.exp(1.96*v**.5),N,E
def wilson(k,n,z=1.96):
    p=k/n; c=(p+z*z/2/n)/(1+z*z/n); h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return max(0,c-h),min(1,c+h)
def lineages(I,k=5):   # genomes with the duplication share a lineage if one is among the five closest genomes of the other
    par={i:i for i in I}; near=np.argsort(D,1)[:,:k]
    def f(i):
        while par[i]!=i: i=par[i]
        return i
    for i in I:
        for j in near[i]:
            if j in par: par[f(i)]=f(j)
    return {i:f(i) for i in I}
O=lineages(np.where(d.duplication)[0])
def relatives(y,match):   # each lineage against the five closest isolates without the duplication, of the same carbapenemase type (and state of OmpK35)
    ok=(d[y].notna()&d.carbapenemase.isin(CP)&((d.OmpK35!='unclear') if 'OmpK35' in match else True)).values; v=d.duplication.values; key=list(zip(*[d[m] for m in match])); r=[]
    for i in np.where(v&ok)[0]:
        c=[j for j in np.argsort(D[i]) if ok[j] and not v[j] and key[j]==key[i] and j!=i][:5]
        if c: r.append((O[i],d[y].iloc[i],d[y].iloc[c].mean()))
    q=pd.DataFrame(r,columns=['o','a','b']).groupby('o').mean(); x=(q.a-q.b).values; g=np.random.default_rng(0); N=1000000; c=0
    for _ in range(10): c+=(np.abs((g.integers(0,2,(N//10,len(x)))*2-1)@x)>=abs(x.sum())-1e-9).sum()
    b=[x[g.integers(0,len(x),len(x))].mean() for _ in range(5000)]; return len(x),len(r),q.a.mean(),q.b.mean(),x.mean(),*np.percentile(b,[2.5,97.5]),(c+1)/(N+1)

# 1 state of OmpK35 and agreement with AMRFinderPlus
print('OmpK35:',d.OmpK35.value_counts().to_dict()); print(pd.crosstab(d.OmpK35,d.OmpK35_truncated_AMRFinderPlus).to_string())
a=d[d.carbapenemase.isin(CP)]; r=a[a.OmpK35!='unclear']; m=r[r.meropenem.notna()]; print('OmpK35 lost, isolates with a carbapenemase and a meropenem result: with the duplication %.0f%%, others %.0f%%'%(100*m[m.duplication].lost.mean(),100*m[~m.duplication].lost.mean()))
# 2 Fig. 8b: share resistant to meropenem
s=[]
for c,l in (('KPC','KPC'),('NDM','NDM'),('OXA-48-like','OXA-48-like'),('several','Several types'),('none','No carbapenemase')):
    for k in ('intact','lost'):
        for u in (True,False): q=d[(d.carbapenemase==c)&(d.OmpK35==k)&(d.duplication==u)].meropenem.dropna(); R,N=int(q.sum()),len(q); s.append((l,k,'duplication' if u else 'no duplication',R,N,100*R/N,*[100*v for v in wilson(R,N)]))
B=pd.DataFrame(s,columns=['Carbapenemase','OmpK35','ompK36','Resistant','Tested','Percent','Lower_95','Upper_95']); B.to_csv(OUT+'/Fig8b.csv',index=False)
# 3 Fig. 8c: odds ratios by drug
s=[]
for y in DRUGS:
    q=r[r[y].notna()]
    for t in (T1,T2): v=mh(q,y,'duplication',t); s.append((LAB.get(y,y.capitalize()),'carbapenemase type'+(' and OmpK35' if t is T2 else ''),*v))
C=pd.DataFrame(s,columns=['Drug','Compared_within_the_same','Odds_ratio','Lower_95','Upper_95','Isolates','With_duplication']); C.to_csv(OUT+'/Fig8c.csv',index=False); print(C.round(2).to_string())
# 4 Supplementary Table 5: other ways to compare
u=a.assign(OmpK35=a.OmpK35.replace('unclear','lost')); rows=[]; full=[]
for lab,q,x,t in (('Same carbapenemase type',r,'duplication',T1),('Same carbapenemase type and OmpK35 state',r,'duplication',T2),('Only isolates with OmpK35 intact',r[~r.lost],'duplication',T1),('Only isolates with OmpK35 lost',r[r.lost],'duplication',T1),('As the second row, and same sequencing project',r,'duplication',T2+['project']),
  ('As the second row, without isolates whose OmpK36 is truncated or interrupted',r[r.OmpK36=='full length'],'duplication',T2),('As the second row, with unreadable OmpK35 counted as lost',u,'duplication',T2),('Loss of OmpK35, same carbapenemase type and duplication state',r,'lost',T1+['duplication']),
  ('Not in the table: as the second row, without isolates whose loop 3 is unreadable or carries another change',r[r.duplication|(r.ompK36_loop3=='no insertion')],'duplication',T2)):
    out=[lab]
    for y in ('meropenem','imipenem'): v=mh(q[q[y].notna()],y,x,t); out+=[f'{v[3]} ({v[4]})',f'{fm(v[0])} ({fm(v[1])}–{fm(v[2])})']; full.append((lab,y,*v))
    rows.append(out)
S=pd.DataFrame(rows,columns=['Comparison','Meropenem, isolates','Meropenem, odds ratio','Imipenem, isolates','Imipenem, odds ratio']); S.iloc[:8].to_csv(OUT+'/Supplementary_Table_5.csv',index=False); print(S.to_string())
W=pd.DataFrame(full,columns=['Comparison','Drug','Odds_ratio','Lower_95','Upper_95','Isolates_in_informative_strata','With_the_feature']); W.to_csv(OUT+'/Other_comparisons.csv',index=False)
# 5 lineages against their closest relatives
L=pd.DataFrame([(LAB.get(y,y.capitalize()),'carbapenemase type'+(' and OmpK35' if t is T2 else ''),*relatives(y,t)) for y in DRUGS for t in (T1,T2)],columns=['Drug','Relatives_matched_on','Lineages','Isolates_with_duplication','Resistant_with_duplication','Resistant_closest_relatives','Difference','Lower_95','Upper_95','P_sign_flip']); L.to_csv(OUT+'/Lineages.csv',index=False); print(L.round(5).to_string())
# 6 meropenem: exact conditional test, and clusters of related isolates drawn again
P=np.array([1.]); k=0
for _,g in m.groupby(T2): c=int(g.duplication.sum()); P=np.convolve(P,stats.hypergeom.pmf(np.arange(c+1),len(g),int(g.meropenem.sum()),c)); k+=int((g.duplication&(g.meropenem==1)).sum())
g=np.random.default_rng(1); G=[x for _,x in m.groupby('group')]; b=[mh(pd.concat([G[i] for i in g.integers(0,len(G),len(G))]),'meropenem','duplication',T2)[0] for _ in range(1000)]
b=np.array(b); print('meropenem, exact p %.0e; %d clusters drawn again: %.0f-%.0f'%(min(1,2*P[k:].sum()),len(G),*np.nanpercentile(b,[2.5,97.5])))
