# Raw reads of gut samples against assembled insertions and arms (Fig. 4i, Supplementary Fig. 11f); needs src/gutreads.py and readscan15.c
# These are the analysis cells in the order they were run. Paths start at the work folder named in CS_WORKDIR.

# ---- Find the public sequencing runs behind the gut genomes
import gzip,numpy as np,pandas as pd,pickle,urllib.request
from concurrent.futures import ThreadPoolExecutor
print(open(AF+'/log').read(), sh(f'ls -la {AF}'))
mg=pd.read_pickle(HB+'/w_meta.pkl'); print(mg.columns.tolist()); print(mg.head(3).T.to_string()[:1500])
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
sam=mg.Sample_accession.unique(); print(len(sam))
def ena(s):
    u=f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={s}&result=read_run&fields=run_accession,library_strategy,library_layout,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes&format=tsv'
    for k in range(4):
        try: 
            t=urllib.request.urlopen(u,timeout=60).read().decode().strip().split('\n'); h=t[0].split('\t'); return [dict(zip(h,l.split('\t')),sample=s) for l in t[1:]]
        except Exception as e: time.sleep(1+2*k)
    return []
with ThreadPoolExecutor(8) as ex: rr=[x for y in ex.map(ena,sam) for x in y]
RU=pd.DataFrame(rr); RU.to_pickle(HB+'/w_runs.pkl'); print(len(RU),RU['sample'].nunique()); print(RU.library_strategy.value_counts().to_dict(),RU.instrument_platform.value_counts().to_dict(),RU.library_layout.value_counts().to_dict())
RU['gb']=RU.fastq_bytes.map(lambda x:sum(int(z) for z in x.split(';') if z)/1e9 if x else np.nan); RU['rl']=RU.base_count.replace('',np.nan).astype(float)/RU.read_count.replace('',np.nan).astype(float); print(RU[['gb','rl']].describe())

# ---- Match gut genomes to their sequencing runs
exec('''
import os,sys,re,time,gzip,pickle,subprocess,ctypes,numpy as np,pandas as pd
W0='$CS_WORKDIR'; N=W0+'/.cache/ncbi'; HB=N+'/hb'; AF=N+'/af'; R=W0+'/.cache/repo/STR_prokaryotes_code'; MS=W0+'/.cache/ms'
def sh(c,t=600):
    r=subprocess.run(c,shell=True,capture_output=True,text=True,timeout=t); return (r.stdout+r.stderr)[-9000:]
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
''')
mg=pd.read_pickle(HB+'/w_meta.pkl'); RU=pd.read_pickle(HB+'/w_runs.pkl'); V=pd.read_pickle(HB+'/V.pkl'); O=pd.read_pickle(HB+'/O.pkl')
RU=RU[(RU.library_strategy=='WGS')&(RU.instrument_platform=='ILLUMINA')&RU.fastq_bytes.notna()].copy()
RU['gb']=RU.fastq_bytes.map(lambda x:sum(int(z) for z in str(x).split(';') if z)/1e9); RU['rl']=RU.base_count.astype(float)/RU.read_count.astype(float)/np.where(RU.library_layout=='PAIRED',2,1)
print(RU[['gb','rl']].describe().round(2)); s=RU.groupby('sample').agg(gb=('gb','sum'),runs=('gb','size'),rl=('rl','max')); m=mg.merge(s,left_on='Sample_accession',right_index=True)
print(m.groupby('Species_rep').agg(n=('gb','size'),med=('gb','median'),rl=('rl','median')).round(2)); print(m.Study_accession.value_counts().head(10)); print(m.columns.tolist())
x=pickle.load(gzip.open(HB+'/w/'+m.Genome.iloc[0]+'.pkz')); print({k:(type(v).__name__,len(v) if hasattr(v,'__len__') else v) for k,v in x.items()}); print({k:(v if len(str(v))<200 else str(v)[:200]) for k,v in x['out'][0].items()} if x['out'] else None)
print(open(AF+'/log').read(), sh(f'ls -la {AF}'))

# ---- Define the flanks around each hairpin arm for the read check
from concurrent.futures import ThreadPoolExecutor
print(sh('ps aux | grep afdb.py | grep -v grep | cut -c1-90; cat /proc/net/dev | tail -3'))
def orient(x):
    c=x['cds']; s=x['seq']; a,b=x['off'],x['off']+x['glen']; L,R_=x['nb']; gl=c[1]-L[2]-1 if L else 0; gr=R_[1]-c[2]-1 if R_ else 0
    if c[3]=='-': s=rc(s); a,b=len(s)-b,len(s)-a; gl,gr=gr,gl
    return s,a,b,gl,gr
def tract(s,i0,i1,u):
    k=len(u); best=None; rots={u[i:]+u[:i] for i in range(k)}
    i=i0
    while i<i1-2*k:
        if s[i:i+k] in rots and s[i+k:i+2*k]==s[i:i+k]:
            p=i
            while p>0 and s[p-1]==s[p-1+k]: p-=1
            q=i+k
            while q<len(s) and s[q]==s[q-k]: q+=1
            if best is None or q-p>best[1]-best[0]: best=(p,q)
            i=q
        else: i+=1
    return best
F_=15; arms=[]
for r in V.itertuples():
    o=pickle.load(gzip.open(f'{HB}/w/{r.g}.pkz')); bb=None
    for y in o['out']:
        if y['kind']!='fam': continue
        s,a,b,gl,gr=orient(y); t=tract(s,b-3,min(len(s),b+300),r.unit)
        if t and (bb is None or abs((t[1]-t[0])/len(r.unit)-r.dn)<abs((bb[1][1]-bb[1][0])/len(r.unit)-r.dn)): bb=(s,t)
    if bb is None: continue
    s,(p,q)=bb; A,B=s[p-F_:p],s[q:q+F_]
    if p<F_ or len(B)<F_ or set(A+B)-set('ACGT'): continue
    arms.append((r.rep,r.sp,r.g,r.unit,r.dn,q-p,A,B,s[p:q]))
AR=pd.DataFrame(arms,columns='rep sp g unit dn ln A B tr'.split()); AR['units']=AR.ln/AR.unit.str.len(); print(AR.groupby('sp').agg(n=('g','size'),mn=('ln','min'),mx=('ln','max'),d=('ln','nunique'))); print((abs(AR.units-AR.dn)<.6).mean(),len(AR)); AR.to_pickle(HB+'/arms_target.pkl')

# ---- Test whether hairpin arms were cut off by contig ends
rows=[]
for r in V.itertuples():
    o=pickle.load(gzip.open(f'{HB}/w/{r.g}.pkz')); bb=None
    for y in o['out']:
        if y['kind']!='fam': continue
        s_,a,b,gl,gr=orient(y)
        for un in (r.unit,rc(r.unit)):
            for side,(i,j) in (('dn',(b-3,min(len(s_),b+300))),('up',(max(0,a-300),a+3))):
                t=tract(s_,i,j,un); cp=(t[1]-t[0])/len(un) if t else 0
                rows.append((r.sp,r.g,side,un,round(cp,2),r.up if side=='up' else r.dn,(t[0]<=1 or t[1]>=len(s_)-1) if t else False, y['clen'], (t[0],len(s_)-t[1]) if t else None))
X=pd.DataFrame(rows,columns='sp g side un cp v edge clen d'.split()); X=X[(X.v>0)&((X.cp-X.v).abs()<.6)].drop_duplicates(['g','side']); print(len(X)); X['big']=X.cp>=2
print(X.groupby(['sp','side']).agg(n=('g','size'),edge=('edge','sum')).to_string())
print(X[(X.side=='dn')].groupby(['sp','edge']).cp.apply(lambda x:dict(x.round().value_counts().sort_index())).to_string())

# ---- Keep only complete arms and list samples small enough to read whole
AR=[]
for r in V.itertuples():
    o=pickle.load(gzip.open(f'{HB}/w/{r.g}.pkz')); 
    for side in ('dn','up'):
        v=r.dn if side=='dn' else r.up; bb=None
        if not v or v!=v: continue
        for y in o['out']:
            if y['kind']!='fam': continue
            s_,a,b,gl,gr=orient(y)
            for un in (r.unit,rc(r.unit)):
                i,j=(b-3,min(len(s_),b+300)) if side=='dn' else (max(0,a-300),a+3); t=tract(s_,i,j,un)
                if t and abs((t[1]-t[0])/len(un)-v)<.6: bb=(s_,t)
        if bb is None: continue
        s_,(p,q)=bb; A,B=s_[max(0,p-F_):p],s_[q:q+F_]; full=len(A)==F_ and len(B)==F_ and not set(A+B)-set('ACGT')
        AR.append((r.rep,r.sp,r.g,side,r.unit,v,q-p,A,B,s_[p:q],full))
AR=pd.DataFrame(AR,columns='rep sp g side unit copies ln A B tr full'.split()); AR['smp']=AR.g.map(mg.set_index('Genome').Sample_accession); AR=AR.join(RU.groupby('sample').agg(gb=('gb','sum'),rl=('rl','max')),on='smp'); AR.to_pickle(HB+'/arms_target.pkl')
z=AR[AR.full&(AR.ln+30<AR.rl)]; print(len(AR),AR.full.sum(),len(z)); print(z.groupby(['sp','side']).agg(n=('g','size'),smp=('smp','nunique'),gb1=('gb',lambda x:(x<1.2).sum()),gb2=('gb',lambda x:(x<2.5).sum()),L=('ln',lambda x:dict(x.value_counts()))).to_string())
S4=O[O['empty']>0].rep.tolist(); m['ok']=1; J=m[m.Species_rep.isin(S4)].sort_values('gb'); print(J.groupby('sp').gb.describe().round(2))
print(open(AF+'/log').read())

# ---- Define junction and arm tests for the raw gut reads
c=open(R+'/src/readscan.c').read().replace('const uint64_t K=(1ULL<<36)-1','const uint64_t K=(1ULL<<30)-1').replace('r>=18','r>=15').replace('int p=17;','int p=14;').replace('t=p+18;t<L&&t-p-18<=200','t=p+15;t<L&&t-p-15<=200').replace('(t-p-18)','(t-p-15)').replace('18 bp','15 bp'); open(N+'/src/readscan15.c','w').write(c); print(sh(f'cd {N}/src && gcc -O3 -march=native -shared -fPIC -o readscan15.so readscan15.c && grep -c "15" readscan15.c'))
def first(sp_seq,ref):
    k=15; pos={ref[i:i+k]:i for i in range(len(ref)-k+1)}; h=[(i,pos[sp_seq[i:i+k]]) for i in range(len(sp_seq)-k+1) if sp_seq[i:i+k] in pos]; return h
JT=[]
for rep in S4:
    fi=[(g,s) for g,r,o in SI if r==rep and not isinstance(o,str) for d,s in o if d==1]; em=[(g,s) for g,r,o in SI if r==rep and not isinstance(o,str) for d,s in o if d==0]
    for g,s in fi:
        best=None
        for g2,e in em:
            h=first(s,e)
            if not h: continue
            L=[x for x in h if x[0]<450 and x[0]-x[1]==0 or (x[0]<450 and abs(x[0]-x[1])<15)]; Rr=[x for x in h if x[0]-x[1]>200]
            if L and Rr:
                i1,e1=max(L); i1+=15;e1+=15; j1,e2=min(Rr); sc=len(h)
                if best is None or sc>best[0]: best=(sc,i1,j1,e1,e2,g2,e)
        if best:
            sc,i1,j1,e1,e2,g2,e=best
            JT.append((rep,g,'filled_left',s[i1-30:i1-15],s[i1+25:i1+40],40)); JT.append((rep,g,'filled_right',s[j1-40:j1-25],s[j1+15:j1+30],40)); 
            if (rep,g2) not in {(x[0],x[1]) for x in JT if x[2]=='empty'}: JT.append((rep,g2,'empty',e[e1-30:e1-15],e[e2+15:e2+30],e2-e1+30)); 
            print(rep,g,'ins',j1-i1,'gap in empty',e2-e1,sc) if len(JT)<12 else None
    # remaining empty genomes: use boundary flanks found in another empty genome of the species
    ref=[x for x in JT if x[0]==rep and x[2]=='empty']
    for g2,e in em:
        if any(x[1]==g2 and x[2]=='empty' for x in JT): continue
        for x in ref:
            i=e.find(x[3]); j=e.find(x[4])
            if i>=0 and j>i: JT.append((rep,g2,'empty',x[3],x[4],j-i-15)); break
JT=pd.DataFrame(JT,columns='rep g test A B d'.split()); JT=JT[(JT.A.str.len()==15)&(JT.B.str.len()==15)&(JT.d>=0)&(JT.d<90)]; print(JT.groupby(['rep','test']).agg(n=('g','nunique'),d=('d',lambda x:sorted(set(x)))))
G2S=mg.set_index('Genome').Sample_accession
a=AR[AR.full&(AR.ln+30<AR.rl-5)]; T1=pd.concat([a.assign(test='arm_'+a.side,d=a.ln)[['rep','g','test','A','B','d']],JT]); T1['smp']=T1.g.map(G2S); T1=T1.join(RU.groupby('sample').agg(gb=('gb','sum')),on='smp')
SS=T1.groupby('smp').agg(gb=('gb','first'),t=('test','size')); SS['arm']=T1[T1.rep.isin(['MGYG000000254','MGYG000003681','MGYG000002453','MGYG000000870','MGYG000002589'])&T1.test.str.startswith('arm')].groupby('smp').size(); SS['jn']=T1[~T1.test.str.startswith('arm')].groupby('smp').size(); SS=SS.fillna(0); SS['score']=(2*SS.arm+3*(SS.jn>0))/np.maximum(SS.gb,.8); SS=SS[SS.gb>.15].sort_values('score',ascending=False); print(len(SS)); print(SS.head(45).describe().round(2)); print(open(AF+'/log').read())
T1.to_pickle(HB+'/reads_targets.pkl'); SS.head(60).to_pickle(HB+'/reads_samples.pkl'); RU.to_pickle(HB+'/reads_runs.pkl')

# ---- Start checking arms and insertions in the raw gut reads
JT2=[]
for rep in S4:
    em=[(g,s) for g,r,o in SI if r==rep and not isinstance(o,str) for d,s in o if d==0]; fi=[(g,s) for g,r,o in SI if r==rep and not isinstance(o,str) for d,s in o if d==1]
    for g2,e in em:
        best=None
        for g,s in fi:
            h=first(s,e); L=[x for x in h if x[0]<450 and abs(x[0]-x[1])<15]; Rr=[x for x in h if x[0]-x[1]>200]
            if L and Rr:
                if best is None or len(h)>best[0]: best=(len(h),max(L)[1]+15,min(Rr)[1])
        if best and 0<=best[2]-best[1]<=75: JT2.append((rep,g2,'empty',e[best[1]-15:best[1]],e[best[2]:best[2]+15],best[2]-best[1]))
JT2=pd.DataFrame(JT2,columns='rep g test A B d'.split()).drop_duplicates(['rep','g']); print(JT2.groupby('rep').d.apply(list))
T1=pd.concat([a.assign(test='arm_'+a.side,d=a.ln)[['rep','g','test','A','B','d']],JT[JT.test!='empty'],JT2],ignore_index=True); T1['smp']=T1.g.map(G2S); T1=T1.join(RU.groupby('sample').agg(gb=('gb','sum')),on='smp')
arr=['MGYG000000254','MGYG000003681','MGYG000002453','MGYG000000870','MGYG000002589']
SS=T1.groupby('smp').agg(gb=('gb','first'),t=('test','size')); SS['arm']=T1[T1.rep.isin(arr)&T1.test.str.startswith('arm')].groupby('smp').size(); SS['jn']=T1[~T1.test.str.startswith('arm')].groupby('smp').size(); SS=SS.fillna(0); SS['score']=(2*SS.arm+3*(SS.jn>0))/np.maximum(SS.gb,.8); SS=SS[SS.gb>.15].sort_values('score',ascending=False)
T1.to_pickle(HB+'/reads_targets.pkl'); SS.head(60).to_pickle(HB+'/reads_samples.pkl')
open(N+'/src/gutreads.py','w').write(r'''# streams metagenome reads of the samples behind gut genomes and counts the distance between exact 15 bp flanks (hairpin arms and insertion junctions)
import sys,os,time,pickle,ctypes,zlib,urllib.request,numpy as np,pandas as pd
from multiprocessing import Pool
HB=sys.argv[1]; SO=sys.argv[2]; CAP=float(sys.argv[3])*1e6; O=HB+'/r'; os.makedirs(O,exist_ok=True)
T=pd.read_pickle(HB+'/reads_targets.pkl'); S=pd.read_pickle(HB+'/reads_samples.pkl').index.tolist(); RU=pd.read_pickle(HB+'/reads_runs.pkl'); K=15
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
enc=lambda s:int(''.join('%d%d'%divmod('ACGT'.index(c),2) for c in s),2)
def one(smp):
    f=f'{O}/{smp}.pk'
    if os.path.exists(f): return
    t=T[T.smp==smp].reset_index(drop=True); n=len(t); A=np.array([enc(x) for x in t.A]+[enc(rc(x)) for x in t.B],np.uint64); B=np.array([enc(x) for x in t.B]+[enc(rc(x)) for x in t.A],np.uint64); cnt=np.zeros((2*n,201),np.int32); bs=ctypes.c_int64(0)
    lib=ctypes.CDLL(SO); lib.scan.restype=ctypes.c_long; V=ctypes.c_void_p; lib.init(A.ctypes.data_as(V),B.ctypes.data_as(V),2*n); tot=0; nr=0; t0=time.time(); files=[u for q in RU[RU['sample']==smp].sort_values('gb',ascending=False).fastq_ftp for u in q.split(';')]
    for u in files:
        if tot>=CAP: break
        got=0; z=zlib.decompressobj(31); buf=b''; r=None; tries=0; size=None
        while tot<CAP:
            try:
                if r is None: r=urllib.request.urlopen(urllib.request.Request('https://'+u,headers={'Range':'bytes=%d-'%got}),timeout=60); size=got+int(r.headers.get('Content-Length',0))
                d=r.read(1<<20)
                if not d and got<size: raise IOError('short')
            except Exception:
                tries+=1; r=None; time.sleep(3*min(tries,8))
                if tries>25: break
                continue
            if not d: break
            got+=len(d); tot+=len(d); o=z.decompress(d)
            while z.eof and z.unused_data: v=z.unused_data; z=zlib.decompressobj(31); o+=z.decompress(v)
            buf+=o; ln=buf.count(b'\n'); c=ln-ln%4
            if c<4: continue
            i=len(buf)
            for _ in range(ln-c+1): i=buf.rfind(b'\n',0,i)
            h=buf[:i+1]; buf=buf[i+1:]; nr+=lib.scan(ctypes.c_char_p(h),ctypes.c_long(len(h)),cnt.ctypes.data_as(V),ctypes.byref(bs))
    pickle.dump(dict(smp=smp,t=t,cnt=cnt[:n]+cnt[n:],reads=nr,bases=bs.value,mb=tot/1e6,files=files),open(f+'.t','wb')); os.replace(f+'.t',f)
    c=cnt[:n]+cnt[n:]; print(smp,round(tot/1e6),'MB',round(bs.value/1e9,2),'Gb',round(time.time()-t0),'s',[(a_,int(d_),{int(k):int(c[i,k]) for k in np.flatnonzero(c[i])}) for i,(a_,d_) in enumerate(zip(t.test,t.d))],flush=True)
if __name__=='__main__':
    with Pool(int(sys.argv[4])) as p: p.map(one,S,chunksize=1)
    print('DONE',flush=True)
''')
subprocess.Popen(['setsid','nohup',sys.executable,N+'/src/gutreads.py',HB,N+'/src/readscan15.so','700','4'],stdout=open(HB+'/reads.log','w'),stderr=subprocess.STDOUT)

# ---- Extend the human-body figure with the read check
code_se=code_se.replace("e.set_xlim(2,23)","e.set_xlim(2,28.5); e.set_xticks([5,10,15,20])").replace("e.text(22.9,i,r.note,va='center',ha='right'","e.text(22,i,r.note,va='center',ha='left'")
open(N+'/src/sfig_candidates.py','w').write(code_se)
t=open(REPO+'/figures/supplementary_figure_8.py').read(); t=t.replace('118*MM','172*MM').replace('H=118','H=172')
i=t.index("for l,x,y0 in (('a',2,5)"); add=r'''
# reads against assembly
f=ax_(16,126,42,38); RD=pd.read_pickle(HB+'/readcheck.pkl'); KN=[('arm','Arm after or before the gene',ARM_,'o'),('filled','Edge of the insertion',FAM,'s'),('empty','Site without it',CT,'D')]
f.plot([10,95],[10,95],color='#BBBBBB',lw=.6,ls=(0,(4,3)),zorder=0)
for k,l,c_,m in KN:
    d=RD[(RD.kind==k)&(RD.reads>0)]; f.scatter(d.d,d.common,s=8+9*np.sqrt(d.reads),marker=m,facecolor='none' if k!='arm' else c_,edgecolor=c_,lw=.8,alpha=.75,label=l)
f.set_xlim(10,95); f.set_ylim(10,95); f.set_xlabel('Distance between flanks\nin the assembly (bp)'); f.set_ylabel('Commonest distance\nin the reads (bp)'); lg=f.legend(loc='upper left',bbox_to_anchor=(1.03,1.0),labelspacing=.7); [h.set_sizes([16]) for h in lg.legend_handles]
f.text(1.06,.52,TXT,transform=f.transAxes,fontsize=6,va='top',linespacing=1.4)
g=ax_(134,126,42,38); Ph=[('Bacteroidota',80.9),('Verrucomicrobiota',75.0),('Planctomycetota',70.5),('Cyanobacteriota',44.0),('Desulfobacterota',37.9),('Campylobacterota',13.7),('Pseudomonadota',13.3),('Bacillota',7.2)]; hp={'Bacteroidota': 52.18, 'Verrucomicrobiota': 34.85, 'Desulfobacterota': 0.0, 'Campylobacterota': 0.0, 'Pseudomonadota': 1.98, 'Bacillota': 9.25, 'Cyanobacteriota': 25.81}
for i,(l,v) in enumerate(Ph):
    g.plot(v,i,'o',ms=3.2,color=FAM)
    if l in hp: g.plot(hp[l],i,'^',ms=3.4,color=HUM)
g.set_yticks(range(len(Ph))); g.set_yticklabels([p[0] for p in Ph]); g.set_ylim(len(Ph)-.4,-.6); g.set_xlim(-3,100); g.set_xticks([0,50,100]); g.set_xlabel('Species with the gene (%)'); g.xaxis.grid(True,lw=.3,color='#E3E3E3'); g.set_axisbelow(True); g.plot([],[],'o',ms=3.2,color=FAM,label='Finished'); g.plot([],[],'^',ms=3.4,color=HUM,label='Human gut'); g.legend(loc='lower center',bbox_to_anchor=(.35,1.0),ncol=2)
'''
t=t[:i]+add.replace('ARM_',"'#D9731A'")+t[i:].replace("('e',121,63))","('e',121,63),('f',2,121),('g',110,121))").replace("SRC8=dict(","SRC8=dict(reads=RD[['species','genome','sample','kind','d','reads','common','agree','exact']],phyla=pd.DataFrame([(l,v,hp.get(l)) for l,v in Ph],columns=['phylum','percent_finished','percent_human_gut']),")
open(N+'/src/sfig_human.py','w').write(t)
def collect():
    rows=[]; info=[]
    for f in glob.glob(HB+'/r/*.pk'):
        o=pickle.load(open(f,'rb')); info.append((o['smp'],o['bases'],o['mb']))
        for i,r in enumerate(o['t'].itertuples()):
            c=o['cnt'][i]; n=int(c.sum()); cm=int(c.argmax()) if n else -1; rows.append((r.rep,r.g,o['smp'],r.test,int(r.d),n,cm,int(c[int(r.d)])))
    d=pd.DataFrame(rows,columns='rep genome sample test d reads common exact'.split()); d['kind']=d.test.str.split('_').str[0]; d['agree']=d.common==d.d; d['species']=d.rep.map(dict(zip(O.rep,O.sp))); return d,pd.DataFrame(info,columns='smp bases mb'.split())
d,info=collect(); print(len(info),info.bases.sum()/1e9); w=d[d.reads>0]; print(w.groupby('kind').agg(n=('agree','size'),agree=('agree','sum'),reads=('reads','sum'),exact=('exact','sum'))); print(d.groupby('kind').size())

# ---- Stop the read download and summarize the read check
import subprocess
subprocess.run('pkill -f gutreads',shell=True)
d,info=collect(); w=d[d.reads>0]; d.to_pickle(HB+'/readcheck.pkl'); info.to_pickle(HB+'/readinfo.pkl')
print(len(info),info['smp'].nunique(),info.bases.sum()/1e9,len(d),len(w),int(w.agree.sum()),int(w.reads.sum()),int(w.exact.sum()),d.species.nunique()); print(w.groupby(['kind','species']).agg(n=('d','size'),dmin=('d','min'),dmax=('d','max'),reads=('reads','sum')))
TXT=f"{len(info)} gut samples, {info.bases.sum()/1e9:.0f} Gb of reads\n{len(w)} of {len(d)} tests with a read across\n{int(w.agree.sum())} of {len(w)} agree with the assembly\n{int(w.exact.sum())} of {int(w.reads.sum())} reads have the same distance"
t=open(N+'/src/sfig_human.py').read(); print(t[:1800]); print([l for l in t.split('\n') if 'savefig' in l or 'open(' in l or 'read_' in l][:20])
