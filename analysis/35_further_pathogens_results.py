"""Duplication in ompK36, repeats in the pump repressors adeN and acrR, and the test against invasive disease (Fig. 8, Supplementary Fig. 29, Supplementary Data 17).

A complete program: python 35_further_pathogens_results.py [data folder]. It needs folder 3_Supplementary_Data and 7_Intermediate_files/clinical.
Its comparison of ompK36 with susceptibility does not account for OmpK35; the paper uses script 43 for that.
Script 34 holds the steps that chose the genomes, read them and drew up the tables.
"""
import os,sys,collections,numpy as np,pandas as pd
from scipy import stats,sparse
from scipy.sparse.csgraph import connected_components
A=sys.argv[1] if len(sys.argv)>1 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); C=A+'/7_Intermediate_files/clinical/repeat_lengths_%s.npz'; X=A+'/3_Supplementary_Data/Supplementary_Data_17_further_pathogens.xlsx'
def lineages(ch,NB,k=5):   # changed genomes share a lineage if one is among the five closest genomes of the other
    I=np.where(ch)[0]
    if not len(I): return I,np.zeros(0,int)
    nb=NB[I,:k]; e=ch[nb]; a=np.repeat(I,k).reshape(-1,k)[e]; pos=np.full(len(ch),-1); pos[I]=np.arange(len(I)); return I,connected_components(sparse.csr_matrix((np.ones(len(a)),(pos[a],pos[nb[e]])),shape=(len(I),)*2),directed=False)[1]
count=lambda ch,NB: len(set(lineages(ch,NB)[1]))
def usual(O):
    r=[]
    for j in range(O.shape[1]):
        b=np.bincount(O[O[:,j]<250,j],minlength=250); r.append(b.argmax())
    return np.array(r)
def pairs(ch,ref,y,use,NB,st=None,m=5):   # mean of each lineage and of the closest relatives without the change
    I,g=lineages(ch,NB); r=[]
    for i,o in zip(I,g):
        if not use[i]: continue
        c=NB[i]; q=ref[c]&use[c]
        if st is not None: q&=st[c]==st[i]
        c=c[q][:m]
        if len(c): r.append((o,y[i],y[c].mean()))
    return pd.DataFrame(r,columns=['o','y','c']).groupby('o').mean()
def signflip(d,B=200000,seed=1):
    d=np.asarray(d); n=len(d)
    if n<=18: s=np.array(np.meshgrid(*[[-1,1]]*n)).reshape(n,-1).T; return (np.abs((s*d).mean(1))>=abs(d.mean())-1e-12).mean()
    s=np.random.default_rng(seed).choice([-1,1],(B,n)); return ((np.abs((s*d).mean(1))>=abs(d.mean())-1e-12).sum()+1)/(B+1)
def susceptibility(col):   # 1 resistant or non-susceptible, 0 otherwise
    return pd.DataFrame([dict(p.split('=')[:2] for p in str(s).strip('"').split(',') if '=' in p) for s in col]).apply(lambda c:c.map({'R':1.,'NS':1.,'I':0.,'S':0.,'SDD':0.,'DD':0.}))
def mantel_haenszel(ch,ref,y,use,st):
    f=pd.DataFrame(dict(ch=ch,y=y,st=st))[use&(ch|ref)]; R=S=a1=a2=a3=0.
    for _,x in f.groupby('st'):
        a,b,c,d=[float(v) for v in ((x.ch&(x.y==1)).sum(),(x.ch&(x.y==0)).sum(),(~x.ch&(x.y==1)).sum(),(~x.ch&(x.y==0)).sum())]; n=a+b+c+d; r,s,P,Q=a*d/n,b*c/n,(a+d)/n,(b+c)/n; R+=r; S+=s; a1+=P*r; a2+=P*s+Q*r; a3+=Q*s
    o=R/S; v=a1/(2*R*R)+a2/(2*R*S)+a3/(2*S*S); return o,o*np.exp(-1.96*v**.5),o*np.exp(1.96*v**.5)

# every frame-shifting repeat in the genes of two species
for nm,tag,bases in (('A_baumannii','ACICU_RS10555','AT'),('K_pneumoniae','KPHS_11900','GC')):
    z=np.load(C%nm); O,NB,ok_=z['lengths'],z['neighbors'],z['unusual']<=15; u=usual(O); k=np.array([len(x) for x in z['unit']]); rows=[]
    for j in range(O.shape[1]):
        w=O[:,j].astype(int); ok=(w<250)&ok_; sh=(w-u[j])%3!=0; lo,ga=ok&sh&(w<u[j]),ok&sh&(w>u[j]); rows.append((count(lo,NB),count(ga,NB)))
    T=pd.DataFrame(rows,columns=['loss','gain']); T['tag'],T['unit'],T['usual'],T['k']=z['locus_tag'],z['unit'],u/k,k; T['total']=T.loss+T.gain; q=T[(T.k==1)&(T.usual==6)&T.unit.isin(list(bases))]; r=q[q.tag==tag].sort_values('total').iloc[-1]
    print(nm,len(O),'genomes,',len(T),'repeats;',len(q),'six-base',bases,'repeats, median',q.total.median(),'|',tag,'losses',r.loss,'gains',r.gain,'| as many or more changes:',int((q.total>=r.total).sum()),'of the same kind,',int((T.total>=r.total).sum()),'of all')

# the duplication in ompK36 against susceptibility
z=np.load(C%'K_pneumoniae'); t=pd.read_excel(X,sheet_name='K pneumoniae genomes').set_index('assembly').loc[list(z['assembly'])]; l3=z['loop3']; dup,none=np.isin(l3,['GD','TD','D']),l3=='none'; print('duplication',int(dup.sum()),'genomes,',count(dup,z['neighbors']),'lineages')
i=np.where(t.susceptibility.notna())[0]; S=susceptibility(t.susceptibility.iloc[i]); enz=t.carbapenemase.values[i]
for d in ('meropenem','imipenem','cefepime','ceftazidime','trimethoprim-sulfamethoxazole','amikacin','gentamicin'):
    y=S[d].values; use=~np.isnan(y); print('  %-30s odds ratio %.1f (%.1f-%.1f)'%((d,)+mantel_haenszel(dup[i],none[i],np.nan_to_num(y),use&(enz!='none'),enz)))
y=S.meropenem.values; print({e:tuple(f'{int(np.nansum(y[(enz==e)&m]))}/{int((~np.isnan(y[(enz==e)&m])).sum())}' for m in (dup[i],none[i])) for e in ('KPC','NDM','OXA-48','none')},'with and without the duplication')

# the adeN repeat against susceptibility; the closest relatives are taken among the tested isolates only in the paper, here among all
g=pd.read_excel(X,sheet_name='adeN by drug'); print(g[['drug','origins','own','rel','p']].round(3).to_string(index=False))

# invasive disease
n=0
for nm in ('N_meningitidis','S_pneumoniae','S_aureus','H_influenzae'):
    z=np.load(C%nm); O,NB,site=z['lengths'],z['neighbors'],z['site']; case=site=='invasive'; ctl=(site=='carriage')|(np.isin(site,['ear','lower airway']) if nm=='H_influenzae' else False); use=(case|ctl)&(z['unusual']<=15); st=pd.factorize(z['project'])[0]; u=usual(O); Z=[]
    for j in range(O.shape[1]):
        w=O[:,j].astype(int); ok=w<250; k=len(z['unit'][j]); tests=[ok&(w<u[j]),ok&(w>u[j])]
        if z['place'][j]=='in' and k%3 and (w[ok]!=u[j]).mean()>.05: tests+=[ok&((w-u[j])%3==f) for f in range(3)]
        for v,ch in enumerate(tests):
            if ch.sum()<20 or (v>1 and ch.sum()>ok.sum()-20): continue
            f=pairs(ch,ok&~ch,case.astype(float),use,NB,st)
            if len(f)>=20: d=f.y-f.c; se=d.std(ddof=1)/len(d)**.5; Z.append(d.mean()/se if se>0 else 0)
    Z=np.array(Z); lam=max(np.median(Z**2)/.4549,1); q=stats.false_discovery_control(2*stats.norm.sf(abs(Z)/lam**.5)); n+=len(Z); print(nm,len(O),'genomes,',len(Z),'changes tested, smallest q %.2f'%q.min())
print(n,'changes in all')
