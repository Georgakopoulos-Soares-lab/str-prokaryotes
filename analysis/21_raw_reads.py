# Check of tract lengths in raw reads (Supplementary Fig. 25)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- List database downloads, count usable raw reads per species, and check the restriction-enzyme site certificate

print(links('https://tubic.org/deg/public/index.php/download',r'gz|zip|csv|dat|rar|txt|aa|download')); print(links('https://tubic.org/doric/download/',r'gz|zip|csv|dat|rar|txt|xls|static|download'))
print(subprocess.run("echo | openssl s_client -proxy ${HTTPS_PROXY#http://} -connect rebase.neb.com:443 -servername rebase.neb.com 2>&1 | grep -E '^ ?[0-9]? ?(s:|i:)|depth|verify' | head -12",shell=True,capture_output=True,text=True).stdout)
f=N+'/case/ena.tsv'
if not os.path.exists(f):
    o=[]
    for i in range(0,len(b),60):
        for k_ in range(3):
            try: s=ena(b[i:i+60]); break
            except Exception as ex: s=''; time.sleep(4)
        l_=s.strip().split('\n'); o+=l_ if i==0 else l_[1:]; time.sleep(.3)
    open(f,'w').write('\n'.join(o))
RN=pd.read_csv(f,sep='\t'); RN=RN.merge(CS[['case','asm','biosample']],left_on='sample_accession',right_on='biosample'); W=RN[(RN.library_strategy=='WGS')&RN.fastq_ftp.notna()].copy(); W['mb']=W.fastq_bytes.map(lambda s:sum(int(x) for x in str(s).split(';') if x))/1e6
print(len(RN),len(W)); I=W[(W.instrument_platform=='ILLUMINA')&(W.library_layout=='PAIRED')&(W.base_count>8e7)]; I=I.sort_values('mb').groupby('asm').head(1); print(I.groupby('case').agg(n=('asm','nunique'),med=('mb','median'),tot=('mb','sum')).round())
print(W.instrument_platform.value_counts().to_dict(), len(os.listdir(N+'/kegg/ko')),len(os.listdir(N+'/kegg/gff')))


# ---- Set up the raw-read check: choose strains, extract tract flanks and compile the read scanner

os.makedirs(N+'/reads',exist_ok=True); CASES=sorted(CS.case.unique()); I['platform']='ILLUMINA'
a0=pickle.load(open(f"{N}/case/an_{CASES[0].replace(' ','_')}.pk",'rb')); print(a0['U'].head(3).to_string(),a0['L'].columns.tolist())
sel=[]
for c in CASES:
    q=I[(I.case==c)&(I.mb>60)].sort_values('mb'); q=q.head(max(12,len(q)//2)).sample(frac=1,random_state=1).head(9); sel.append(q)
sel=pd.concat(sel); sel.to_pickle(N+'/reads/sel.pkl'); print(len(sel),sel.mb.sum())
open(N+'/src/readscan.c','w').write(r'''
// counts, for each repeat locus, the length between two exact 18 bp flanks in every read that spans both
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
static uint64_t *HK; static int32_t *HV,*NX; static uint64_t M; static int NE; static const uint64_t *EK,*EO; 
static inline uint64_t mix(uint64_t x){x^=x>>31;x*=0x9E3779B97F4A7C15ULL;x^=x>>29;return x;}
void init(const uint64_t*a,const uint64_t*b,int n){ // entry e: first flank a[e], second flank b[e]
  if(HV){free(HV);free(NX);} NE=n;EK=a;EO=b;M=1;while(M<(uint64_t)n*8)M<<=1; HV=malloc(M*4);memset(HV,255,M*4);NX=malloc(n*4);
  for(int e=0;e<n;e++){uint64_t h=mix(a[e])&(M-1);NX[e]=HV[h];HV[h]=e;} }
static int8_t T[256]; static int ready=0;
// buffer of whole fastq records; returns number of reads; cnt[e*201+len]
long scan(const char*s,long n,int32_t*cnt,int64_t*bases){
  if(!ready){memset(T,-1,256);T['A']=0;T['C']=1;T['G']=2;T['T']=3;ready=1;}
  const uint64_t K=(1ULL<<36)-1; long i=0,line=0,nr=0; static uint64_t km[1000]; static char ok[1000];
  while(i<n){ const char*e=memchr(s+i,'\n',n-i); long j=e?e-s:n; if(line%4==1){ int L=j-i; if(L>1000)L=1000; nr++; *bases+=L; uint64_t x=0;int r=0;
      for(int p=0;p<L;p++){int b=T[(unsigned char)s[i+p]]; if(b<0){r=0;x=0;b=0;}else r++; x=((x<<2)|b)&K; km[p]=x; ok[p]=r>=18;}
      for(int p=17;p<L;p++) if(ok[p]) for(int32_t q=HV[mix(km[p])&(M-1)];q>=0;q=NX[q]) if(EK[q]==km[p]){ uint64_t w=EO[q]; for(int t=p+18;t<L&&t-p-18<=200;t++) if(ok[t]&&km[t]==w){cnt[(long)q*201+(t-p-18)]++;break;} } }
    line++; i=j+1; }
  return nr; }
''')
print(subprocess.run(['gcc','-O3','-march=native','-shared','-fPIC','-o',N+'/src/readscan.so',N+'/src/readscan.c'],capture_output=True,text=True).stderr)
t0=time.time(); u='https://'+sel.fastq_ftp.iloc[0].split(';')[0]; r=urllib.request.urlopen(u,timeout=60); n=0
while n<4e7: d=r.read(1<<20); n+=len(d); 
print(u,n/1e6/(time.time()-t0),'MB/s'); print(sel.groupby('case').size().to_dict())


# ---- Restart the raw-read check with fewer connections and resumable downloads

subprocess.run("pkill -f 'src/readcheck.py'",shell=True); time.sleep(1)
s=open(N+'/src/readcheck.py').read()
s=s.replace("r=urllib.request.urlopen('https://'+url.split(';')[0],timeout=60)","u0='https://'+url.split(';')[0]; tries=0; r=None")
s=s.replace("while bs.value<30*G and got<1.6e8 and time.time()-t0<420:\n            d=r.read(1<<20)\n            if not d: break","""while bs.value<20*G and got<1.6e8 and time.time()-t0<600:
            try:
                if r is None: r=urllib.request.urlopen(urllib.request.Request(u0,headers={'Range':'bytes=%d-'%got}),timeout=60); size=got+int(r.headers.get('Content-Length',0))
                d=r.read(1<<20)
                if not d and got<size: raise IOError('short')
            except Exception:
                tries+=1; r=None; time.sleep(4*tries)
                if tries>6: break
                continue
            if not d: break""").replace('Pool(10)','Pool(5)').replace("S=pd.read_pickle(D+'/sel.pkl')","S=pd.read_pickle(D+'/sel.pkl').groupby('case').head(6); S=S.iloc[np.argsort(S.groupby('case').cumcount().values,kind='stable')]")
open(N+'/src/readcheck.py','w').write(s)
for f in glob.glob(N+'/reads/*.pk'):
    if pickle.load(open(f,'rb'))['cov']<15: os.remove(f)
RCP=subprocess.Popen([sys.executable,N+'/src/readcheck.py',N],stdout=open(N+'/reads/log','w'),stderr=subprocess.STDOUT,start_new_session=True)
# essential genes: match DEG proteins to the annotated proteins of the same genome
DEGp=collections.defaultdict(dict)
with gzip.open(N+'/db/DEG10.aa.gz','rt',errors='replace') as h: t_=h.read()
for r in t_.split('>')[1:]: a,q=r.split('\n',1); DEGp[a[:7]][a.strip()]=q.replace('\n','').rstrip('*')
print(len(DEGp),sum(map(len,DEGp.values()))); O2=OK[OK.asm.notna()&OK.medium.str.contains('ich|LB|blood|MH|agar|7H|TSB|BHI|medium',case=False)].copy(); O2['n']=[len(DEGp.get(d,{})) for d in O2.deg]; print(O2[['org','asm','deg','ess','n','method','medium']].to_string()); print(CC[269][:0]); print(sum(a in set(panel) for a in O2.asm))


# ---- Compare tract lengths in raw reads with the assembled genomes

rows=[]; cov=[]
for f in glob.glob(N+'/reads/GCF*.pk'):
    d=pickle.load(open(f,'rb')); cov.append((d['case'],d['asm'],d['run'],d['cov'],d['mb']))
    for l,c in zip(d['loci'],d['cnt']):
        n=int(c.sum()); md=int(c.argmax()); rows.append((d['case'],d['asm'],int(l[0]),l[1],l[2],l[3],bool(l[4]),l[5]>1,l[6],n,md,c.max()/max(n,1),c[l[3]]/max(n,1) if l[3]<=200 else 0))
RD=pd.DataFrame(rows,columns='case asm key k c ln ins variable switch n mode top_share asm_share'.split()); cov=pd.DataFrame(cov,columns='case asm run cov mb'.split()); RD['cls']=RD.c.map(lambda x:RC[int(x)]); RD['sw']=RD.switch>=.8
print(len(cov),cov.groupby('case').size().to_dict()); print('spanning reads per locus',RD.n.describe()[['25%','50%','75%']].to_dict(),'share with 8+',(RD.n>=8).mean())
G=RD[RD.n>=8].copy(); G['agree']=G['mode']==G.ln
def tabl(g): return pd.Series(dict(n=len(g),loci=g[['case','key']].drop_duplicates().shape[0],agree=g.agree.mean(),within=(abs(g['mode']-g.ln)<=g.k).mean()))
print(G.groupby('variable').apply(tabl).round(4)); print(G[G.variable].groupby('sw').apply(tabl).round(4)); print(G[G.variable].groupby('cls').apply(tabl).round(3)); print(G[G.variable].groupby('case').apply(tabl).round(3)); 
G['lb']=pd.cut(G.ln,[0,9,11,14,19,29,200]); print(G[G.variable&(G.k==1)].groupby('lb').apply(tabl).round(3)); print(G[G.variable&(G.k>1)].groupby('lb').apply(tabl).round(3))
# loci whose assembled lengths differ between sequenced strains: do reads differ too?
ou=[]
for (c,k),g in G[G.variable].groupby(['case','key']):
    if len(g)>=2 and g.ln.nunique()>1: ou.append((c,k,g.cls.iloc[0],bool(g.sw.iloc[0]),len(g),g['mode'].nunique()>1,g.agree.all(), g.ln.iloc[0]))
OU=pd.DataFrame(ou,columns='case key cls sw strains reads_differ all_agree ln'.split()); print(len(OU),'reads also differ',OU.reads_differ.mean(),'all strains agree',OU.all_agree.mean()); print(OU.groupby('sw')[['reads_differ','all_agree']].agg(['mean','size']).round(3)); print(OU.groupby('cls')[['reads_differ']].agg(['mean','size']).round(3)); print(OU.groupby('case')[['reads_differ']].agg(['mean','size']).round(3))
pickle.dump((RD,cov,OU),open(N+'/reads/result.pkl','wb'))


# ---- Finish the read comparison and check genomes without short reads

def tabl(g): return pd.Series(dict(n=len(g),agree=g.agree.mean(),within=(abs(g['mode']-g.ln)<=g.k).mean(),top_share=g.top_share.median(),low=(g.top_share<.8).mean()))
V_=G[G.variable].copy(); V_['lb']=pd.cut(V_.ln,[0,9,11,14,19,29,200]); T_=lambda g,by:g.groupby(by,observed=True)[['agree','mode','ln','k','top_share']].apply(tabl).round(3)
print(T_(V_,'case')); print(T_(V_[V_.k==1],'lb')); print(T_(V_[V_.k>1],'lb')); print(V_[~V_.agree][['case','asm','cls','ln','mode','n','top_share','sw']].to_string())
ou=[]
for (c,k_),g in V_.groupby(['case','key']):
    if len(g)>=2 and g.ln.nunique()>1: ou.append((c,k_,g.cls.iloc[0],bool(g.sw.iloc[0]),len(g),g['mode'].nunique()>1,g.agree.all()))
OU=pd.DataFrame(ou,columns='case key cls sw strains reads_differ all_agree'.split()); print(len(OU),'reads also differ',OU.reads_differ.sum(),'all strains agree',OU.all_agree.sum()); print(OU.groupby('sw')[['reads_differ','all_agree']].agg(['sum','size'])); print(OU.groupby('cls')[['reads_differ']].agg(['sum','size']))
nv=RD[RD.variable]; print('variable loci tested',V_[['case','key']].drop_duplicates().shape[0],'switched',V_[V_.sw][['case','key']].drop_duplicates().shape[0]); print('median reads',G.n.median())
# private tract alleles in genomes with and without short-read data
ill=set(W[W.instrument_platform.isin(['ILLUMINA','DNBSEQ','BGISEQ'])].asm); anyr=set(W.asm); pr=[]
for c in CASES:
    U=pickle.load(open(f"{N}/case/an_{c.replace(' ','_')}.pk",'rb'))['U']; asms=pickle.load(open(f"{N}/case/out_{c.replace(' ','_')}.pk",'rb'))['asms']; al=U.groupby(['key','val']).gi.transform('nunique'); n_=U.groupby('key').gi.transform('nunique'); u=U[n_>=20]; al=al[n_>=20]
    for l,s_ in (('A/T tract',u.c==0),('G/C tract',u.c==1),('other units',u.c>1)): x=pd.DataFrame(dict(gi=u.gi[s_],p=(al[s_]==1))).groupby('gi').p.agg(['sum','size']); pr+= [(c,asms[i],l,a,b,'short reads' if asms[i] in ill else ('long reads only' if asms[i] in anyr else 'reads not found')) for i,a,b in x.itertuples()]
PR=pd.DataFrame(pr,columns='case asm cls private n src'.split()); PR['rate']=PR.private/PR.n; print(PR.groupby(['cls','src']).agg(genomes=('asm','size'),private=('private','sum'),n=('n','sum'),median=('private','median')).assign(rate=lambda x:x.private/x.n).round(5).to_string())
pickle.dump((RD,cov,OU,PR),open(N+'/reads/result.pkl','wb'))


# ---- Compare private tract lengths in genomes with and without short reads

WR=RN[(RN.library_strategy=='WGS')]; ill=set(WR[WR.instrument_platform.isin(['ILLUMINA','DNBSEQ','BGISEQ'])].asm); anyr=set(WR.asm); pr=[]
for c in CASES:
    U=pickle.load(open(f"{N}/case/an_{c.replace(' ','_')}.pk",'rb'))['U'].reset_index(drop=True); asms=pickle.load(open(f"{N}/case/out_{c.replace(' ','_')}.pk",'rb'))['asms']; al=U.groupby(['key','val']).gi.transform('nunique'); n_=U.groupby('key').gi.transform('nunique')
    for l,s_ in (('A/T tract',U.c==0),('G/C tract',U.c==1),('other units',U.c>1)):
        s_=s_&(n_>=20); x=pd.DataFrame(dict(gi=U.gi[s_],p=(al[s_]==1).astype(int))).groupby('gi').p.agg(['sum','size']); pr+=[(c,asms[i],l,a,b,'short reads' if asms[i] in ill else ('long reads only' if asms[i] in anyr else 'reads not found')) for i,a,b in x.itertuples()]
PR=pd.DataFrame(pr,columns='case asm cls private n src'.split()); PR['rate']=PR.private/PR.n; print(PR.groupby(['cls','src']).agg(genomes=('asm','size'),private=('private','sum'),n=('n','sum'),median=('private','median'),q95=('private',lambda x:x.quantile(.95))).assign(rate=lambda x:x.private/x.n).round(5).to_string())
print(PR[PR.src!='reads not found'].groupby(['case','cls','src']).rate.mean().unstack(['cls','src']).round(4).to_string())
r_=[]
for l,g in PR.groupby('cls'):
    a=g[g.src!='reads not found']; b_=a.groupby(['case','src']).agg(p=('private','sum'),n=('n','sum')).reset_index().pivot(index='case',columns='src'); num_=(b_['p']['long reads only']*b_['n']['short reads']/(b_['n'].sum(axis=1))); den=(b_['p']['short reads']*b_['n']['long reads only']/(b_['n'].sum(axis=1))); mh=num_.sum()/den.sum(); rng=np.random.default_rng(1); bs_=[]
    gg={(c,s):x[['private','n']].values for (c,s),x in a.groupby(['case','src'])}
    for _ in range(1000):
        nu=de=0
        for c in CASES:
            L_=gg.get((c,'long reads only')); S__=gg.get((c,'short reads'))
            if L_ is None or S__ is None: continue
            l1=L_[rng.integers(0,len(L_),len(L_))].sum(0); s1=S__[rng.integers(0,len(S__),len(S__))].sum(0); nu+=l1[0]*s1[1]/(l1[1]+s1[1]); de+=s1[0]*l1[1]/(l1[1]+s1[1])
        bs_.append(nu/de)
    r_.append((l,mh,*np.percentile(bs_,[2.5,97.5])))
MHr=pd.DataFrame(r_,columns='cls long_only_over_short lo hi'.split()); print(MHr.round(2)); pickle.dump((RD,cov,OU,PR,MHr),open(N+'/reads/result.pkl','wb'))


# ---- Test how far private tract lengths drive the variable loci, and look up the new references

out=[]
for c in CASES:
    a_=pickle.load(open(f"{N}/case/an_{c.replace(' ','_')}.pk",'rb')); U,L_=a_['U'],a_['L']; v_=set(L_.key[L_.alleles>1]); u=U[U.key.isin(v_)]; ac=u.groupby(['key','val']).gi.nunique().reset_index(name='n'); s2=ac[ac.n>=2].groupby('key').size().reindex(list(v_)).fillna(0); q=L_[L_.key.isin(v_)].copy(); q['robust']=q.key.map(s2)>=2; q['case']=c; out.append(q[['case','key','c','k','switch','ins','alleles','n','robust']])
VL=pd.concat(out); print(len(VL),'variable loci; still variable when single-genome lengths are ignored',VL.robust.mean().round(3)); VL['base']=VL.k==1; print(VL.groupby('base').robust.agg(['mean','size']).round(3)); sw_=VL[VL.switch>=.8]; print('switched',len(sw_),sw_.robust.mean().round(3)); tst=VL[VL.switch.notna()]; print('testable',len(tst),(tst.switch>=.8).mean().round(3),'robust only',tst.robust.sum(),(tst[tst.robust].switch>=.8).mean().round(3)); pickle.dump(VL,open(N+'/reads/robust.pkl','wb'))
q=H1[(H1[:,6]==0)]; i=pd.Series(q[:,8]).value_counts(); mmr=np.flatnonzero(np.asarray(MK[:,names.index[names.name=='Mismatch repair'][0]].todense()).ravel()>0); dr=np.flatnonzero(np.asarray(MK[:,names.index[names.name=='DNA replication'][0]].todense()).ravel()>0)
for nm_,z_ in (('mismatch repair',mmr),('replication',dr)): x=i.reindex(z_).fillna(0).sort_values(ascending=False)[:7]; bp=np.bincount(fam[m],weights=ln[m],minlength=nX); print(nm_,[(plist[int(a)],int(b),round(b/(i.sum()*bp[int(a)]/bp.sum()),2)) for a,b in x.items()])

# ---- Draw the extended Figure 5 and two new supplementary figures

import matplotlib; matplotlib.use('Agg'); import natfig as nf, matplotlib.pyplot as plt, matplotlib as mpl; nf.style(); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.lines import Line2D
os.chdir(STR_WORK+'/results')
def save(fig,nm): fig.savefig(f'figures_nc/{nm}.pdf'); fig.savefig(f'figures_nc/{nm}.png'); plt.close(fig)
FC=pd.read_pickle(N+'/FC.pkl'); A1,A2,IGO=pickle.load(open(N+'/A12.pkl','rb')); xl=pd.ExcelFile('ncomms/Source_Data.xlsx'); F5a=xl.parse('Fig5a'); F5b=xl.parse('Fig5b')
s=[c for c in CC if "code5=r'''" in c][-1]; code5=re.search(r"code5=r'''(.*?)'''",s,re.S).group(1)
H1h=156; f0=118/H1h; b0=1-f0; code5=code5.replace('118*nf.MM',f'{H1h}*nf.MM')
sc=lambda m_:f"add_axes([{m_.group(1)},{float(m_.group(2))*f0+b0:.4f},{m_.group(3)},{float(m_.group(4))*f0:.4f}])"; code5=re.sub(r'add_axes\(\[([\d.]+),([\d.]+),([\d.]+),([\d.]+)\]\)',sc,code5)
code5=re.sub(r"\(\('a',.*?\)\): fig\.text",lambda m_:"(('a',.006,%.3f),('b',.006,%.3f),('c',.415,%.3f),('d',.006,%.3f),('e',.006,%.3f)): fig.text"%(.965*f0+b0,.65*f0+b0,.965*f0+b0,.345*f0+b0,.235),code5)
exec(code5)
gn=['Type I, specificity','Type I, methylase','Type I, nuclease','Type III, methylase','Type III, nuclease','Type II, cytosine methylase','Type II, nuclease','Type IV']; ylab=['Type I, specificity subunit','Type I, methylase subunit','Type I, nuclease subunit','Type III, methylase subunit','Type III, nuclease subunit','Cytosine methylases','Type II, nuclease','Type IV, nuclease']; yy=np.array([8.6,7.6,6.6,5.2,4.2,2.8,1.8,.8])
for j,(l,c_,t_) in enumerate((('G/C tract',nf.GCc,'G/C tracts'),('all frame-shifting',nf.ISO,'All frame-shifting repeats'),('6 or 9 bp unit',nf.FIN,'6 or 9 bp units'))):
    ax=fig.add_axes([.215+j*.262,.045,.225,.155]); q=RM[RM['repeat']==l].set_index('group').loc[gn]; nf.forest(ax,q.ratio,np.maximum(q.lo,.05),q.hi,yy,c_,fill=((q.lo>1)|(q.hi<1)).values); nf.logt(ax,'x',[.1,.3,1,3]); ax.set_xlim(.05,9); ax.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); ax.set_ylim(.2,9.3); ax.set_yticks(yy,ylab if j==0 else []); ax.tick_params(axis='y',length=0); ax.set_title(t_,loc='center',fontsize=6.5); ax.set_xlabel('Observed / expected')
# Shows: Figure_5: where repeats sit in and between genes, in 22 gene classes and in restriction systems by type. In type I systems G/C tracts are 5.7 times as frequent as expected in the specificity subunit and 0.35 times in the nuclease.
# Changed: added panel e on restriction systems by type
# Methods: Figure_5_repeats_in_genes.pdf, Figure_5_repeats_in_genes.png
# 1. Placed every repeat of 11,900 finished genomes in a gene or between genes; genes were classed by annotated name.
# 2. Took restriction-system subunits from KEGG groups and names; type III methylases are methyltransferases within two genes of a type III nuclease.
# 3. Expected counts follow coding length by class and intergenic length by orientation of the flanking genes.
# 4. No genome counts for more than 20 repeats; bars are 95% intervals from resampling taxonomic orders.
save(fig,'Figure_5_repeats_in_genes')
# --- KEGG, essential genes, curated origins
fig=plt.figure(figsize=(nf.W,140*nf.MM)); rng=np.random.default_rng(2); a=fig.add_axes([.085,.60,.40,.335]); order_=['A/T tract','G/C tract','2 or 4 bp unit','5, 7 or 8 bp unit','3 bp unit','6 or 9 bp unit','array']; lab_=['A/T\ntracts','G/C\ntracts','2 or 4','5, 7, 8','3','6 or 9','Arrays']; q=EK[EK.exp>=10]
for i,l in enumerate(order_):
    for d,mt_,c_,mk_ in ((-.19,True,nf.MAG,'^'),(.19,False,nf.FIN,'o')):
        v_=np.sort(q[(q['repeat']==l)&(q.metabolism==mt_)].ratio.clip(.03)); a.plot(i+d+(np.arange(len(v_))%7-3)*.035,v_,mk_,ms=1.9,mfc='none',mec=c_,mew=.45,alpha=.9); a.plot([i+d-.15,i+d+.15],[np.median(v_)]*2,color=nf.INK,lw=1.3,zorder=5)
nf.logt(a,'y',[.03,.1,.3,1,3],['≤0.03','0.1','0.3','1','3']); a.axhline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.set_xticks(range(7),lab_); a.set_ylabel('Repeats, observed / expected'); a.legend([Line2D([],[],ls='',marker='^',mfc='none',mec=nf.MAG,ms=3),Line2D([],[],ls='',marker='o',mfc='none',mec=nf.FIN,ms=3),Line2D([],[],color=nf.INK,lw=1.3)],['88 metabolic pathways','48 other pathways','median'],loc='lower left',bbox_to_anchor=(0,1.0),ncols=3); a.set_xlabel('Repeat type; numbers are unit lengths (bp)')
b=fig.add_axes([.745,.52,.24,.415]); J=CKn.sort_values('bc'); y=np.arange(len(J)); nf.forest(b,J.b,J.b-1.96*J.se,J.b+1.96*J.se,y+.17,nf.FIN,ms=2.8); nf.forest(b,J.b_new,J.b_new-1.96*J.se_new,J.b_new+1.96*J.se_new,y-.17,nf.ISO,'s',ms=2.6); b.axvline(0,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); b.set_yticks(y,J.name.str.replace('Pentose and glucuronate interconversions','Pentose, glucuronate interconversion').str.replace('Amino sugar and nucleotide sugar metabolism','Amino and nucleotide sugars')); b.tick_params(axis='y',length=0); b.set_xlabel('Log$_2$ arrays per SD of pathway content'); b.legend([Line2D([],[],marker='o',color=nf.FIN,ms=3,lw=.8),Line2D([],[],marker='s',color=nf.ISO,ms=2.8,lw=.8)],['finished genomes','new species'],loc='lower right',bbox_to_anchor=(1.02,1.0),ncols=2); b.set_ylim(-.7,len(J)-.3)
c=fig.add_axes([.15,.09,.29,.30]); ty=['A/T tract','G/C tract','2 or 4 bp unit','3 bp unit','6 or 9 bp unit']; tl=['A/T tracts','G/C tracts','2 or 4 bp units','3 bp units','6 or 9 bp units']; yb=np.arange(5)[::-1]
for g_n,c_,m_,d in (('often essential',nf.FIN,'o',.15),('rarely essential',nf.MAG,'^',-.15)): q=ES[ES.genes==g_n].set_index('repeat').loc[ty]; nf.forest(c,q.head_on_over_codirectional,q.lo,q.hi,yb+d,c_,m_,label=g_n+' genes',fill=((q.lo>1)|(q.hi<1)).values)
nf.logt(c,'x',[.8,1,1.2,1.5]); c.set_xlim(.72,1.62); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.set_yticks(yb,tl); c.tick_params(axis='y',length=0); c.set_xlabel('Repeats, head-on / co-directional genes'); c.legend([Line2D([],[],marker='o',color=nf.FIN,ms=3,lw=.8),Line2D([],[],marker='^',color=nf.MAG,ms=3,lw=.8)],['often essential','rarely essential'],loc='lower left',bbox_to_anchor=(0,1.0),ncols=2); c.set_ylim(-.5,4.5)
LPa,STa,PAa=pickle.load(open(N+'/doric_robust.pkl','rb')); LP0,ST0_,*_=pickle.load(open(N+'/path4.pkl','rb'))[9:11]; e=fig.add_axes([.745,.09,.24,.30]); x=LP0.merge(LPa,on='name',suffixes=('','_a')); e.plot([.4,4],[.4,4],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); e.plot(x.late_early,x.late_early_a,'o',ms=2.8,mfc='none',mec=nf.FIN,mew=.6); nf.logt(e,'x',[.5,1,2]); nf.logt(e,'y',[.5,1,2]); e.set_xlim(.45,3); e.set_ylim(.45,3); e.set_xlabel('Pathway genes, late / early,\nall 2,244 chromosomes'); e.set_ylabel('Same, 1,578 chromosomes\nwith agreeing origin')
for l_,x_,y_ in (('a',.006,.975),('b',.505,.975),('c',.006,.43),('d',.505,.43)): fig.text(x_,y_,l_,fontsize=8,fontweight='bold',va='center')
# Shows: Supplementary_Figure_10: KEGG pathways, essential genes and curated origins. The median metabolic pathway has 0.26 times the expected arrays, other pathways 0.56; A/T tracts are 1.42 times as frequent in head-on essential genes.
# Methods: Supplementary_Figure_10_kegg_essential.pdf, Supplementary_Figure_10_kegg_essential.png
# 1. Learned from 518 genomes in KEGG which KEGG group each annotated product belongs to and applied this to 11,900 finished genomes.
# 2. Compared repeats per KEGG pathway with coding length; no genome counts for more than 20 repeats.
# 3. Related the number of annotated families per pathway to array number by phylogenetic regression in two sets of species.
# 4. Called a product often essential if it was essential in at least half of the tested species, and rarely essential if in at most a tenth.
# 5. Repeated the origin analysis on chromosomes whose origin agrees within 5% with the DoriC database.
save(fig,'Supplementary_Figure_10_kegg_essential')
# --- raw reads
fig=plt.figure(figsize=(nf.W,62*nf.MM)); a=fig.add_axes([.07,.19,.235,.68]); vv=V_[V_.ln<=80]; ct=vv.groupby(['ln','mode']).size().reset_index(name='n'); a.plot([5,85],[5,85],color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.scatter(ct.ln,ct['mode'],s=2+3*np.log2(ct.n),facecolors='none',edgecolors=nf.FIN,linewidths=.6); a.set_xlabel('Tract length in assembly (bp)'); a.set_ylabel('Commonest length in reads (bp)'); a.set_xlim(5,85); a.set_ylim(5,85)
b=fig.add_axes([.40,.19,.24,.68]); V_['one']=V_.k==1; bins=[0,9,11,14,19,29,200]; bl=['≤9','10–11','12–14','15–19','20–29','≥30']; V_['lb']=pd.cut(V_.ln,bins,labels=bl)
from scipy.stats import binomtest
for o_,c_,m_,d,t_ in ((True,nf.GCc,'o',-.1,'single-base tracts'),(False,nf.ISO,'s',.1,'longer units')):
    g=V_[V_.one==o_].groupby('lb',observed=True).agree.agg(['sum','size']); xi=np.array([bl.index(z) for z in g.index])+d; ci=[binomtest(int(s1),int(n1)).proportion_ci(method='wilson') for s1,n1 in g.values]; b.vlines(xi,[z.low*100 for z in ci],[z.high*100 for z in ci],color=c_,lw=.8); b.plot(xi,100*g['sum']/g['size'],m_,color=c_,ms=3.2,label=t_)
b.set_xticks(range(6),bl); b.set_ylim(60,101); b.set_xlabel('Tract length in assembly (bp)'); b.set_ylabel('Reads agree with assembly (%)'); b.legend(loc='lower left')
c=fig.add_axes([.80,.19,.185,.68]); nf.forest(c,MHr.long_only_over_short,MHr.lo,MHr.hi,[2,1,0],nf.MAG,fill=((MHr.lo>1)|(MHr.hi<1)).values); c.set_yticks([2,1,0],['A/T tracts','G/C tracts','Longer units']); c.tick_params(axis='y',length=0); nf.logt(c,'x',[1,1.5,2,3]); c.set_xlim(.8,3); c.set_ylim(-.6,2.6); c.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); c.set_xlabel('Lengths found in one genome only,\nlong reads only / with short reads')
for l_,x_ in (('a',.006),('b',.335),('c',.685)): fig.text(x_,.955,l_,fontsize=8,fontweight='bold',va='center')
# Shows: Supplementary_Figure_11: raw reads confirm assembled tract lengths. In 72 strains of twelve species the commonest read length equals the assembled length at 99.7% of variable-locus tests; genomes from long reads alone have 1.8 times as many private A/T lengths.
# Methods: Supplementary_Figure_11_raw_reads.pdf, Supplementary_Figure_11_raw_reads.png
# 1. Took six strains from each of twelve species with public Illumina reads and read about 20-fold coverage per strain.
# 2. Counted the distance between the exact 18 bp flanks of each tract in every read that spans it; kept loci with at least eight such reads.
# 3. Compared the commonest length in the reads with the length in the assembled genome; bars are 95% Wilson intervals.
# 4. Counted tract lengths seen in one genome only, in genomes with and without short reads, combined over species with bootstrap intervals.
save(fig,'Supplementary_Figure_11_raw_reads')

