"""Repeats and patient outcome: recomputes the published numbers from Supplementary Data 21

A complete program: python 50_repeats_and_patient_outcome.py [data folder]
Prints the odds ratios for oipA, sabA and sabB in H. pylori by diagnosis, the outcome of bedaquiline treatment by mutation in Rv0678, and the state of four switching genes
in N. meningitidis from invasive disease and from carriers, compared within study. Needs openpyxl. Half a minute. The steps from public genomes to the workbook are in patient_outcome/.
"""
import sys,os,glob,numpy as np,pandas as pd
from scipy import stats
A=sys.argv[1] if len(sys.argv)>1 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data')
X=pd.ExcelFile(glob.glob(A+'/3_Supplementary_Data/Supplementary_Data_21_*.xlsx')[0]); sheet=lambda n,**k:X.parse(n,keep_default_na=False,**k)
def test(y,x,strata):
    "Mantel-Haenszel odds ratio with the Robins-Breslow-Greenland interval, and the p-value of the score test within strata"
    R=S=a1=a2=a3=O=E=V=0
    for s in pd.unique(strata):
        k=strata==s; a,b,c,d=(x&y)[k].sum(),(x&~y)[k].sum(),(~x&y)[k].sum(),(~x&~y)[k].sum(); n=a+b+c+d
        if not (a+b)*(c+d)*(a+c)*(b+d): continue   # nothing to compare in this stratum
        r,t,p,q=a*d/n,b*c/n,(a+d)/n,(b+c)/n; R+=r; S+=t; a1+=p*r; a2+=p*t+q*r; a3+=q*t; O+=a; E+=(a+b)*(a+c)/n; V+=(a+b)*(c+d)*(a+c)*(b+d)/(n*n*(n-1))
    o=R/S; v=a1/(2*R*R)+a2/(2*R*S)+a3/(2*S*S); return o,o*np.exp(-1.96*v**.5),o*np.exp(1.96*v**.5),2*stats.norm.sf(abs(O-E)/V**.5)
show=lambda r:f'{r[0]:.2f} ({r[1]:.2f}-{r[2]:.2f}), p = {r[3]:.2g}'
o=sheet('oipA genomes'); o=o[o.counted=='yes']; s=sheet('sabA and sabB genomes')
print('H. pylori: odds ratio for the gene on, against gastritis or no disease\n')
for g,t in (('oipA',o),('sabB',s),('sabA',s)):
    t=t[t[g].isin(['on','off'])]; print(g,'on:',', '.join(f'{d} {(q[g]=="on").sum()}/{len(q)}' for d,q in t.groupby('diagnosis')))
    for d in (['ulcer','cancer'],['ulcer'],['cancer']):
        q=t[t.diagnosis.isin(d+['gastritis','no disease'])]; y=q.diagnosis.isin(d).values; x=(q[g]=='on').values
        print(f'  {" or ".join(d):16s} within study {show(test(y,x,q.bioproject.values))}; and cagA status {show(test(y,x,(q.bioproject+q.cagA).values))}')
r=sheet('Rv0678 patients',dtype=str); r=r[r.outcome_group!='unknown']; n={k:((q.outcome_group=='unfavorable').sum(),len(q)) for k,q in r.groupby('Rv0678')}; print('\nM. tuberculosis, died or failed treatment by mutation in Rv0678:',', '.join(f'{k} {a}/{b}' for k,(a,b) in n.items()))
a,b=n['base gained or lost in a run'],n['no mutation']; print(f'  gained or lost base against no mutation: Fisher p = {stats.fisher_exact([[a[0],a[1]-a[0]],[b[0],b[1]-b[0]]])[1]:.2g}')
m=sheet('Meningococcus genomes'); print('\nN. meningitidis: odds ratio for the gene on, invasive disease against carriage')
for g in ('siaD','lgtG','hmbR','nalP'):
    q=m[m[g].isin(['on','off'])&m.isolate_from.isin(['invasive','carriage'])]; y=(q.isolate_from=='invasive').values; x=(q[g]=='on').values; print(f'  {g}: on in {x[y].mean():.0%} and {x[~y].mean():.0%}; within study {show(test(y,x,q.bioproject.values))}')
print('  The difference in nalP is mostly one between strain families: within study and family it is 1.73 (1.05-2.85) and does not pass correction (sheet Meningococcus tests).')
