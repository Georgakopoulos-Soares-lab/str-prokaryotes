# TIGR02436 in the human microbiome (Fig. 3, Supplementary Fig. 20); needs src/hbmod.py
# Analysis steps in the order they were run. Paths start at the work folder named in STR_WORK.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Choose assembled metagenomes

gm=M[M.site=='gut'].drop_duplicates('Genome').set_index('Genome'); P=[pickle.load(open(f,'rb')) for f in glob.glob(HB+'/p/*.pkl')]; carr=set(); sp=[]
for o in P:
    s=o['s']; nm=gm.Lineage.get(s,'').split('s__')[-1]
    if o['rows']:
        A=np.array([v for v in o['rows'].values()]); cols=np.array(o['cols']); comp=gm.Completeness.reindex(cols).values; m=comp>=90; carr|=set(cols[A.any(0)]); fr=A[:,m]; sp.append((s,nm,len(cols),A.any(0).mean(),fr.any(0).mean() if m.any() else np.nan,int(m.sum()),fr.mean(1).max() if m.any() else np.nan,len(A),fr.sum(0).mean() if m.any() else np.nan))
    else: sp.append((s,nm,int((gm.Species_rep==s).sum()),0,0,0,0,0,0))
S=pd.DataFrame(sp,columns='rep sp n share share90 n90 topcluster clusters meancopies'.split()); print(len(P),'species with the gene in any genome',(S.clusters>0).sum(),(S.clusters>0).mean().round(3),'genomes carrying',len(carr))
Z=gm[gm.Species_rep.isin([o['s'] for o in P])]; Z=Z[Z.Genome_type=='MAG'] if (Z.Genome_type=='MAG').any() else Z
sm=Z.assign(c=Z.index.isin(carr)).groupby('Sample_accession').c.agg(['sum','size']); print('samples',len(sm),'with a carrier genome',(sm['sum']>0).mean().round(3)); 
for k in (1,5,10,20,40): q=sm[sm['size']>=k]; print('samples with >=',k,'genomes',len(q),(q['sum']>0).mean().round(3),'median share of genomes with gene',(q['sum']/q['size']).median().round(3))
mt=Z.drop_duplicates('Sample_accession').set_index('Sample_accession').Continent; q=sm[sm['size']>=10].join(mt); print(q.groupby('Continent').apply(lambda d:pd.Series(dict(n=len(d),prev=(d['sum']>0).mean(),share=(d['sum']/d['size']).median()))).round(3))
w=S[(S.clusters>0)&(S.n90>=20)]; print('species n90>=20 with gene',len(w),'share of near-complete genomes: <10%',(w.share90<.1).sum(),'10-90%',((w.share90>=.1)&(w.share90<=.9)).sum(),'>90%',(w.share90>.9).sum()); print(w.sort_values('n',ascending=False).head(25)[['sp','n','share90','clusters','topcluster','meancopies']].round(2).to_string())
E=pd.read_pickle(HB+'/ena_sel.pkl').set_index('analysis_accession'); r=[]
for f in glob.glob(HB+'/m/*.pkz'):
    o=pickle.load(gzip.open(f)); fl=[x for x in o['out'] if x['kind']=='fam']; r.append((o['g'],E.site[o['g']],E.study_accession[o['g']],o['nf'],o['na'],np.median(o['mk']),np.mean(o['mk']),o['bp'],o['tot'],o['ncon'],o['ncds']))
Me=pd.DataFrame(r,columns='acc site study nf na mkmed mk bp tot ncon ncds'.split()); Me['cpg']=Me.nf/Me.mk.clip(lower=.5); print(Me.groupby('site').agg(n=('nf','size'),pos=('nf',lambda x:(x>0).mean()),fam=('nf','sum'),mk=('mk','sum'),bp=('bp','sum')).assign(cpg=lambda d:d.fam/d.mk).round(3)); Me.to_pickle(HB+'/Me.pkl'); S.to_pickle(HB+'/S.pkl'); sm.join(mt).to_pickle(HB+'/sm.pkl')


# ---- Read species genomes and metagenomes

import os,sys,time,pandas as pd,multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
HB=STR_WORK+'/.cache/ncbi/hb'; sys.path.insert(0,HB); import hbmod
M=[]
for s in ('vaginal','oral','skin','gut'):
    d=pd.read_csv(f'{HB}/{s}_meta.tsv',sep='\t',low_memory=False); d['site']=s; r=d[d.Genome==d.Species_rep]; print(s,len(d),'species',len(r),'samples',d.Sample_accession.nunique(),r.Genome_type.value_counts().to_dict(),'phyla',r.Lineage.str.extract('p__([^;]*)')[0].value_counts().head(6).to_dict(),r.FTP_download.iloc[0][-110:]); M.append(d)
M=pd.concat(M); M.to_pickle(HB+'/meta.pkl'); R=M[M.Genome==M.Species_rep]; R=R.assign(u=R.FTP_download.str.replace('human-gut/v2.0/','human-gut/v2.0.2/').str.replace('human-gut/v2.0.1/','human-gut/v2.0.2/').str.replace('human-oral/v1.0/','human-oral/v1.0.1/'))
J=[(g,u,f'{HB}/g/{g}.pkz') for g,u in zip(R.Genome,R.u)]; os.makedirs(HB+'/m',exist_ok=True); t0=time.time(); res=[]
with ProcessPoolExecutor(8,mp_context=mp.get_context('fork')) as ex:
    for k,r in enumerate(ex.map(hbmod.genome,J,chunksize=4)):
        res.append(r)
        if k%400==0: print(k,round(time.time()-t0),r,flush=True)
    print(sum(r==1 for r in res),len(res),[r for r in res if r!=1][:4],round(time.time()-t0),flush=True)
    S=pd.read_pickle(HB+'/ena_sel.pkl'); J2=[(a,u.split(';')[0],f'{HB}/m/{a}.pkz',8e6) for a,u in zip(S.analysis_accession,S.generated_ftp)]; t0=time.time(); r2=[]
    for k,r in enumerate(ex.map(hbmod.meta,J2)):
        r2.append(r)
        if k%20==0: print('m',k,round(time.time()-t0),r,flush=True)
print(sum(r==1 for r in r2),len(r2),[r for r in r2 if r!=1][:5])


# ---- Gene in pan-genomes

import os,sys,time,pickle,pandas as pd
from concurrent.futures import ThreadPoolExecutor
HB=STR_WORK+'/.cache/ncbi/hb'; sys.path.insert(0,HB); import hbmod
M=pd.read_pickle(HB+'/meta.pkl'); G=M[M.site=='gut']; n=G.Species_rep.value_counts(); sp=n[n>=30].index.tolist(); print('species',len(sp),'genomes',n[sp].sum(),'of',len(G),flush=True)
FT='https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/species_catalogue/'; os.makedirs(HB+'/p',exist_ok=True)
def one(s):
    f=f'{HB}/p/{s}.pkl'
    if os.path.exists(f): return 1
    b=f'{FT}{s[:-2]}/{s}/pan-genome/'
    try:
        p=hbmod.dl(b+'pan-genome.fna').decode(); seq={}
        for x in p.split('>')[1:]: h,q=x.split('\n',1); seq[h.split(None,1)[0]]=q.replace('\n','').upper()
        ks=[k for k in seq if 210<=len(seq[k])<=900]; pr=[hbmod.tr(seq[k]) or 'X' for k in ks]; a,v=hbmod.scan(pr,[hbmod.H1,hbmod.H2]); hit={ks[i]:pr[i] for i in a if i not in v}; o=dict(s=s,ng=len(seq),hit=hit,av=len(v),rows={},cols=None)
        if hit:
            r=hbmod.dl(b+'gene_presence_absence.Rtab').decode(); i=r.index('\n'); o['cols']=r[:i].split('\t')[1:]
            for k in hit:
                j=r.find('\n'+k+'\t')
                if j>=0: e=r.find('\n',j+1); o['rows'][k]=[int(z)>0 for z in r[j+1:e if e>0 else None].split('\t')[1:]]
        pickle.dump(o,open(f,'wb')); return 1
    except Exception as e: return s+repr(e)[:80]
t0=time.time(); res=[]
with ThreadPoolExecutor(14) as ex:
    for k,r in enumerate(ex.map(one,sp)):
        res.append(r)
        if k%100==0: print(k,round(time.time()-t0),r,flush=True)
print(sum(r==1 for r in res),len(res),[r for r in res if r!=1][:5])


# ---- Counts, hairpins and arrays

import os,glob,gzip,pickle,ctypes,re,collections,time,numpy as np,pandas as pd
HB=STR_WORK+'/.cache/ncbi/hb'; FH=STR_WORK+'/.cache/ncbi/fhb'
while len(glob.glob(HB+'/g/*.pkz'))<6050 and time.time()%1e9>0:
    n0=len(glob.glob(HB+'/g/*.pkz')); time.sleep(15)
    if len(glob.glob(HB+'/g/*.pkz'))==n0: break
M=pd.read_pickle(HB+'/meta.pkl'); R=M[M.Genome==M.Species_rep].drop_duplicates('Genome').set_index('Genome')
lib=ctypes.CDLL(FH+'/ir.so'); cmp=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(cmp)[::-1]
def ir(U,V):
    o=(ctypes.c_int*6)(); s=lib.ir(U.encode(),len(U),V.encode(),len(V),o); return (s,)+tuple(o)
lar=ctypes.CDLL(HB+'/arr.so')
def arrc(s):
    o=(ctypes.c_int*300)(); c=lar.arrays(s.encode(),len(s),o,100); return [(o[3*i],o[3*i]+o[3*i+1],o[3*i+2]) for i in range(c)]
G=[];T=[]; NB=[]
for f in glob.glob(HB+'/g/*.pkz'):
    o=pickle.load(gzip.open(f)); g=o['g']; near=0
    G.append((g,o['nf'],o['na'],o['ncds'],o['bp'],o['gc'],o['ncon'],len(o['arr'])))
    for x in o['out']:
        c=x['cds']; s=x['seq']; a,b=x['off'],x['off']+x['glen']; Lb,Rb=x['nb']; gl=c[1]-Lb[2]-1 if Lb else None; gr=Rb[1]-c[2]-1 if Rb else None; sl=bool(Lb and Lb[3]==c[3]); sr=bool(Rb and Rb[3]==c[3]); p1=Lb[4] if Lb else ''; p2=Rb[4] if Rb else ''
        el=a; er=len(s)-b
        if c[3]=='-': s=rc(s); a,b=len(s)-b,len(s)-a; gl,gr,sl,sr,p1,p2=gr,gl,sr,sl,p2,p1
        T.append((g,x['kind'],c[5],s,a,b,gl,gr,sl,sr,p1,p2))
G=pd.DataFrame(G,columns='g nf na ncds bp gc ncon narr'.split()).set_index('g').join(R[['site','Lineage','Completeness','Contamination','Genome_type']]); print(len(G))
for k,t in (('ph','p__'),('or','o__'),('fa','f__'),('gen','g__'),('sp','s__')): G[k]=G.Lineage.str.extract(t+'([^;]*)')[0]
G['ph']=G.ph.str.replace(r'_[A-Z]$','',regex=True).replace({'Firmicutes':'Bacillota','Proteobacteria':'Pseudomonadota','Actinobacteriota':'Actinomycetota'})
T=pd.DataFrame(T,columns='g kind id s a b gu gd su sd pu pd'.split()); W=150
r=[ir(s[max(0,a-W):a],s[b:b+W]) for s,a,b in zip(T.s,T.a,T.b)]; T[['irs','u0','u1','v0','v1','pairs','L']]=r; T['full']=(T.a>=W)&(T.s.str.len()-T.b>=W)
def na(x):
    n=0; det=[]
    for p,q,k in arrc(x.s):
        if q<=x.a+3 and x.gu is not None and x.gu==x.gu and p>=x.a-min(300,max(x.gu,0))-3: det.append(('up',x.s[p:p+k],(q-p)//k))
        elif p>=x.b-3 and x.gd is not None and x.gd==x.gd and q<=x.b+min(300,max(x.gd,0))+3: det.append(('dn',x.s[p:p+k],(q-p)//k))
    return det
T['arr']=[na(x) for x in T.itertuples()]; T['na']=T['arr'].map(len); T=T.join(G[['site','ph','fa','gen']],on='g'); T.to_pickle(HB+'/T.pkl'); G.to_pickle(HB+'/G.pkl')
q=G.groupby('site').agg(species=('nf','size'),withgene=('nf',lambda x:(x>0).sum()),copies=('nf','sum'),avd=('na',lambda x:(x>0).sum())); q['pct']=100*q.withgene/q.species; print(q)
t=G.groupby(['site','ph']).nf.agg(['size',lambda x:(x>0).sum()]); t.columns=['n','k']; t['pct']=(100*t.k/t.n).round(1); print(t[t.n>=20].to_string())
print(G[G.nf>0].nlargest(12,'nf')[['site','sp','nf']].to_string())
F=T[(T.kind=='fam')&T.full]; C=T[(T.kind=='ctl')&T.full]; print('complete flanks',len(F),len(C),'of',(T.kind=='fam').sum())
print('same strand both',(T[T.kind=='fam'].dropna(subset=['gu','gd'])).eval('su&sd').mean())
rg=np.random.default_rng(1)
def boot(f,F,C):
    a=F.assign(x=f(F)).groupby('gen').x.agg(['sum','size']); b=C.assign(x=f(C)).groupby('gen').x.agg(['sum','size']); A=a.join(b,how='outer',rsuffix='c').fillna(0).values.astype(float); bs=np.array([(lambda s:(s[0]/s[1],s[2]/s[3]))(A[rg.integers(0,len(A),len(A))].sum(0)) for _ in range(2000)]); s=A.sum(0); return round(s[0]/s[1],4),round(s[2]/s[3],4),np.percentile(bs,[2.5,97.5],axis=0).round(4).T.tolist()
print('hairpin',boot(lambda t:t.irs>=30,F,C)); print('array',boot(lambda t:t.na>0,F,C)); 
for s in ('gut','oral','skin','vaginal'): a=F[F.site==s]; b=C[C.site==s]; print(s,len(a),(a.irs>=30).mean().round(3),(b.irs>=30).mean().round(3),(a.na>0).mean().round(3),(b.na>0).mean().round(3))


# ---- Insertion test and link to arrays

def run(s,u):
    k=len(u); best=0; rots={u[i:]+u[:i] for i in range(k)}; i=0;L=len(s)
    while i+k<=L:
        if s[i:i+k] in rots:
            j=i+k
            while j<L and s[j]==s[j-k]: j+=1
            best=max(best,(j-i)/k); i=max(i+1,j-k+1)
        else: i+=1
    return best
gi=lambda v:int(v) if v==v and v is not None else 0
def opp(x,side): return x.s[x.b:x.b+max(0,min(300,gi(x.gd)))] if side=='up' else x.s[max(0,x.a-max(0,min(300,gi(x.gu)))):x.a]
for lab,D in (('fam',F),('ctl',C)):
    r=[(run(opp(x,sd),rc(u)),x.irs) for x in D.itertuples() for sd,u,c in x.arr]; print(lab,'arrays',len(r),'complement>=2 opposite',np.mean([z[0]>=2 for z in r]).round(3) if r else None,'loci',(D.na>0).sum())
# arrays in arms
inn=tot=0; cov=[0,0]
for x in F[F.irs>=30].itertuples():
    lu=min(x.a,150); A0=x.a-lu+x.u0; A1=x.a-lu+x.u1; B0=x.b+x.v0; B1=x.b+x.v1; cov[0]+=(A1-A0)+(B1-B0); cov[1]+=max(0,min(300,gi(x.gu)))+max(0,min(300,gi(x.gd)))
    for p,q,k in arrc(x.s):
        if q<=x.a+3 and p>=x.a-min(300,max(gi(x.gu),0))-3: tot+=1; inn+= (q>A0+3 and p<A1-3)
        elif p>=x.b-3 and q<=x.b+min(300,max(gi(x.gd),0))+3: tot+=1; inn+= (p<B1-3 and q>B0+3)
print('at hairpins: arrays in arms',inn,tot,round(inn/max(tot,1),3),'arm share of gaps',round(cov[0]/cov[1],3)); h=F[F.irs>=30]; print('pairs',h.pairs.median(),'element',((150-h.u0)+(h.b-h.a)+h.v1).median(),'n',len(h),'genera',h.gen.nunique())
# insertion test on named neighbours within taxonomic families
adj=collections.defaultdict(set); fams=G.fa.to_dict()
for f in glob.glob(HB+'/g/*.pkz'):
    o=pickle.load(gzip.open(f)); g=o['g']; fa=fams.get(g)
    if not isinstance(fa,str) or not fa: continue
    pn=o['pn']; tb=sorted(o['tab'],key=lambda c:(c[0],c[1]))
    for x,y in zip(tb,tb[1:]):
        if x[0]==y[0] and x[3]==y[3]:
            a,b=(x,y) if x[3] else (y,x)
            if pn[a[4]]!='hypothetical protein' and pn[b[4]]!='hypothetical protein': adj[(fa,pn[a[4]],pn[b[4]])].add(g)
nfa=G.fa.value_counts()
def ins(D):
    D=D[D.su&D.sd&(D.pu!='hypothetical protein')&(D.pd!='hypothetical protein')&D.fa.map(nfa).ge(6)]; return D.assign(x=[len(adj.get((z.fa,z.pu,z.pd),set())-{z.g})>0 for z in D.itertuples()])
a,b=ins(T[T.kind=='fam']),ins(T[T.kind=='ctl']); print('insertion',len(a),len(b),'families',a.fa.nunique(),boot(lambda t:t.x,a,b))
print(collections.Counter(zip(a.pu,a.pd)).most_common(14)); a.drop(columns=['arr']).to_pickle(HB+'/ins.pkl')
# association with arrays, within genus
d=G[(G.Completeness>=80)&(G.bp>0)].copy(); d['y']=np.log(d.narr+.5); d['h']=(d.nf>0)*1.; d['l']=np.log(d.bp/(d.Completeness/100)); d['g1']=100*d.gc; d['g2']=(d.g1-45)**2; d['c']=d.Completeness; d=d[d.gen.fillna('')!='']
def fe(d,key):
    v=['y','h','l','g1','g2','c']; w=d[v]-d.groupby(key)[v].transform('mean'); X=w[v[1:]].values; Y=w.y.values; be=np.linalg.lstsq(X,Y,rcond=None)[0]; r=Y-X@be; Ai=np.linalg.inv(X.T@X); S=np.zeros((5,5))
    for _,i in pd.Series(range(len(d))).groupby(d[key].values): q=X[i.values].T@r[i.values]; S+=np.outer(q,q)
    se=np.sqrt((Ai@S@Ai)[0,0]); return np.exp([be[0],be[0]-1.96*se,be[0]+1.96*se]).round(3)
for k in ('gen','fa','or'): print('arrays with/without gene within',k,fe(d[d[k].notna()],k),len(d))


# ---- Genomes for the comparison between samples

import sys; sys.path.insert(0,HB); import hbmod
from concurrent.futures import ThreadPoolExecutor
n=M[M.site=='gut'].Species_rep.value_counts()
c=F[(F.na>0)&(F.irs>=24)&(F.site=='gut')].assign(n=lambda t:t.g.map(n)); c=c[c.n>=20]; c['sp']=c.g.map(G.sp)
print(c.sort_values('n',ascending=False)[['g','sp','ph','n','irs','pu','pd','arr']].to_string(max_colwidth=60))
pk=c.sort_values('n',ascending=False).drop_duplicates('g').head(24).g.tolist(); mg=M[(M.site=='gut')&M.Species_rep.isin(pk)]; mg=mg[(mg.Completeness>=80)].drop_duplicates(['Species_rep','Sample_accession']).sample(frac=1,random_state=3).groupby('Species_rep').head(60)
os.makedirs(HB+'/w',exist_ok=True); J=[(g,u.replace('human-gut/v2.0/','human-gut/v2.0.2/').replace('human-gut/v2.0.1/','human-gut/v2.0.2/'),f'{HB}/w/{g}.pkz') for g,u in zip(mg.Genome,mg.FTP_download)]; print(len(pk),len(J),flush=True); t0=time.time()
with ThreadPoolExecutor(10) as ex: r=list(ex.map(hbmod.genome,J))
print(sum(x==1 for x in r),len(r),[x for x in r if x!=1][:3],round(time.time()-t0)); mg.to_pickle(HB+'/w_meta.pkl')


# ---- Comparison between samples

km=lambda s,k=14:{s[i:i+k] for i in range(len(s)-k+1)}
def orient(x):
    c=x['cds']; s=x['seq']; a,b=x['off'],x['off']+x['glen']; L,R_=x['nb']; gl=c[1]-L[2]-1 if L else 0; gr=R_[1]-c[2]-1 if R_ else 0
    if c[3]=='-': s=rc(s); a,b=len(s)-b,len(s)-a; gl,gr=gr,gl
    return s,a,b,gl,gr
mg=pd.read_pickle(HB+'/w_meta.pkl'); W_={}
for g in mg.Genome:
    f=f'{HB}/w/{g}.pkz'
    if os.path.exists(f): W_[g]=pickle.load(gzip.open(f))
print(len(W_)); sp_of=mg.set_index('Genome').Species_rep
rows=[];occ=[]
for x in c.itertuples():
    gs=[g for g in W_ if sp_of[g]==x.g]; 
    if len(gs)<10: continue
    Uc,Vc=km(x.s[max(0,x.a-600):max(0,x.a-max(gi(x.gu),0))]),km(x.s[x.b+max(gi(x.gd),0):x.b+600]); side,u,cp=max(x.arr,key=lambda z:z[2]); uu=u if side=='up' else rc(u)
    n1=n0=0
    for g in gs:
        o=W_[g]; best=None
        for y in o['out']:
            if y['kind']!='fam': continue
            s,a,b,gl,gr=orient(y); k1=len(Uc&km(s[:a]))/max(1,len(Uc)); k2=len(Vc&km(s[b:]))/max(1,len(Vc))
            if max(k1,k2)>.35 and (best is None or k1+k2>best[0]): best=(k1+k2,s,a,b,gl,gr)
        if best:
            _,s,a,b,gl,gr=best; U=s[max(0,a-min(300,max(gl,0))):a] if gl>0 else s[max(0,a-200):a]; V=s[b:b+min(300,gr)] if gr>0 else s[b:b+200]; n1+=1
            if len(U)>25 and len(V)>25: rows.append((x.g,x.sp,x.pu,x.pd,uu,g,round(run(U,uu),2),round(run(V,rc(uu)),2),ir(U[-150:],V[:150])[0]))
        elif x.pu!='hypothetical protein' and x.pd!='hypothetical protein':
            tb=sorted(o['tab'],key=lambda c:(c[0],c[1])); pn=o['pn']
            for p,q in zip(tb,tb[1:]):
                if p[0]==q[0] and p[3]==q[3]:
                    A,Bq=(p,q) if p[3] else (q,p)
                    if pn[A[4]]==x.pu and pn[Bq[4]]==x.pd: n0+=1; break
    occ.append((x.g,x.sp,x.pu,x.pd,len(gs),n1,n0))
V_=pd.DataFrame(rows,columns='rep sp pu pd unit g up dn irs'.split()); O=pd.DataFrame(occ,columns='rep sp pu pd genomes filled empty'.split()); print(O.to_string(max_colwidth=40))
for k,d in V_.groupby(['sp','unit']): print(k,len(d),'up',collections.Counter(d.up.round().astype(int)).most_common(8),'dn',collections.Counter(d.dn.round().astype(int)).most_common(8),'distinct pairs',d[['up','dn']].drop_duplicates().shape[0])
V_.to_pickle(HB+'/V.pkl'); O.to_pickle(HB+'/O.pkl')


# ---- Gut samples and metagenomes

gm=M[M.site=='gut'].drop_duplicates('Genome').set_index('Genome'); P=[pickle.load(open(f,'rb')) for f in glob.glob(HB+'/p/*.pkl')]; carr=set(); sp=[]
for o in P:
    s=o['s']; nm=gm.Lineage.get(s,'').split('s__')[-1]
    if o['rows']:
        A=np.array([v for v in o['rows'].values()]); cols=np.array(o['cols']); comp=gm.Completeness.reindex(cols).values; m=comp>=90; carr|=set(cols[A.any(0)]); fr=A[:,m]; sp.append((s,nm,len(cols),A.any(0).mean(),fr.any(0).mean() if m.any() else np.nan,int(m.sum()),fr.mean(1).max() if m.any() else np.nan,len(A),fr.sum(0).mean() if m.any() else np.nan))
    else: sp.append((s,nm,int((gm.Species_rep==s).sum()),0,0,0,0,0,0))
S=pd.DataFrame(sp,columns='rep sp n share share90 n90 topcluster clusters meancopies'.split()); print(len(P),'species with the gene in any genome',(S.clusters>0).sum(),(S.clusters>0).mean().round(3),'genomes carrying',len(carr))
Z=gm[gm.Species_rep.isin([o['s'] for o in P])]; Z=Z[Z.Genome_type=='MAG'] if (Z.Genome_type=='MAG').any() else Z
sm=Z.assign(c=Z.index.isin(carr)).groupby('Sample_accession').c.agg(['sum','size']); print('samples',len(sm),'with a carrier genome',(sm['sum']>0).mean().round(3)); 
for k in (1,5,10,20,40): q=sm[sm['size']>=k]; print('samples with >=',k,'genomes',len(q),(q['sum']>0).mean().round(3),'median share of genomes with gene',(q['sum']/q['size']).median().round(3))
mt=Z.drop_duplicates('Sample_accession').set_index('Sample_accession').Continent; q=sm[sm['size']>=10].join(mt); print(q.groupby('Continent').apply(lambda d:pd.Series(dict(n=len(d),prev=(d['sum']>0).mean(),share=(d['sum']/d['size']).median()))).round(3))
w=S[(S.clusters>0)&(S.n90>=20)]; print('species n90>=20 with gene',len(w),'share of near-complete genomes: <10%',(w.share90<.1).sum(),'10-90%',((w.share90>=.1)&(w.share90<=.9)).sum(),'>90%',(w.share90>.9).sum()); print(w.sort_values('n',ascending=False).head(25)[['sp','n','share90','clusters','topcluster','meancopies']].round(2).to_string())
E=pd.read_pickle(HB+'/ena_sel.pkl').set_index('analysis_accession'); r=[]
for f in glob.glob(HB+'/m/*.pkz'):
    o=pickle.load(gzip.open(f)); fl=[x for x in o['out'] if x['kind']=='fam']; r.append((o['g'],E.site[o['g']],E.study_accession[o['g']],o['nf'],o['na'],np.median(o['mk']),np.mean(o['mk']),o['bp'],o['tot'],o['ncon'],o['ncds']))
Me=pd.DataFrame(r,columns='acc site study nf na mkmed mk bp tot ncon ncds'.split()); Me['cpg']=Me.nf/Me.mk.clip(lower=.5); print(Me.groupby('site').agg(n=('nf','size'),pos=('nf',lambda x:(x>0).mean()),fam=('nf','sum'),mk=('mk','sum'),bp=('bp','sum')).assign(cpg=lambda d:d.fam/d.mk).round(3)); Me.to_pickle(HB+'/Me.pkl'); S.to_pickle(HB+'/S.pkl'); sm.join(mt).to_pickle(HB+'/sm.pkl')

