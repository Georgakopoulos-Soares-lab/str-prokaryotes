# KEGG pathways and restriction systems (Supplementary Figs. 15, 16 and 22 to 24)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.
# The table of repeats per KEGG pathway needs the variables made by 17_pathways_origin.py.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Test raw-read archives and download the KEGG tables

import os
for u in ('https://ftp.sra.ebi.ac.uk/vol1/fastq/','https://sra-pub-run-odp.s3.amazonaws.com/','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi','https://api.github.com/repos/mdmparis/defense-finder-models','https://raw.githubusercontent.com/mdmparis/defense-finder-models/master/README.md'): print(u,t(u,100))
W0=STR_WORK; N=W0+'/.cache/ncbi'; K=N+'/kegg'; os.makedirs(K,exist_ok=True)
for p in ('info/kegg','list/ko','list/pathway','list/module','link/pathway/ko','link/module/ko','link/ko/ec','get/br:ko00001','get/br:ko00002','list/organism'):
    f=K+'/'+p.replace('/','_').replace(':','_')+'.txt'
    if not os.path.exists(f):
        try: b=urllib.request.urlopen('https://rest.kegg.jp/'+p,timeout=80).read(); open(f,'wb').write(b)
        except Exception as e: print(p,e); time.sleep(1); continue
        time.sleep(1)
    s=open(f).read(); print(p,len(s),s.count('\n'),repr(s[:140]))


# ---- Find KEGG genomes that are in the finished-genome panel

import sys,re,json,glob,pickle,collections,numpy as np,pandas as pd
sys.path.insert(0,N+'/src'); print(open(K+'/info_kegg.txt').read()[:900])
def kg(p,f=None,tries=3):
    f=K+'/'+(f or p.replace('/','_').replace(':','_'))+'.txt'
    if os.path.exists(f): return open(f).read()
    for i in range(tries):
        try: b=urllib.request.urlopen('https://rest.kegg.jp/'+p,timeout=60).read(); open(f,'wb').write(b); time.sleep(.5); return b.decode()
        except urllib.error.HTTPError as e:
            if e.code in(400,404): time.sleep(.5); return None
            time.sleep(5)
        except Exception: time.sleep(5)
g=kg('list/genome'); L=g.strip().split('\n'); print(len(L),L[:3],L[5000:5002])
print(kg('get/gn:eco')[:900])
print(kg('link/ko/eco')[:200]); print((kg('conv/ncbi-proteinid/eco') or '')[:200])
npz=np.load(N+'/panelgenes.npz'); panel=npz['panel'].tolist(); print(len(panel),panel[:3])


# ---- Pick reference genomes spread over prokaryotic orders and fetch their KEGG gene assignments

ids=[l.split('\t')[0] for l in L]; rng=np.random.default_rng(11); pick=list(rng.permutation(ids[600:])[:1500]); E={}
for i in range(0,len(pick),10):
    s=kg('get/'+'+'.join('gn:'+x for x in pick[i:i+10]),f'gn_{i}')
    for e in (s or '').split('///'):
        o=re.search(r'ORG_CODE\s+(\S+)',e); a=re.search(r'Assembly: (GC[AF]_(\d+)\.\d+)',e); l=re.search(r'LINEAGE\s+(.+(?:\n\s{12}.+)*)',e)
        if o and a and l:
            q=[x.strip() for x in re.sub(r'\s+',' ',l.group(1).split('ORG_GROUP')[0]).split(';')]
            if q[0] in('Bacteria','Archaea'): E[o.group(1)]=(a.group(1),a.group(2),q[0],next((x for x in q if x.endswith('ales')),q[min(3,len(q)-1)]),q[-1])
E=pd.DataFrame(E,index=['acc','num','dom','order','species']).T; print(len(E),E.dom.value_counts().to_dict(),E.order.nunique())
CG=pd.read_pickle(N+'/CG.pkl'); print(CG.columns.tolist()[:25]); 


# ---- Start fetching gene assignments and annotations for the reference genomes, and test the new sites

import subprocess
CGi=CG if 'GCF' in str(CG.index[0]) else CG.set_index('assembly_accession'); num={a.split('_')[1].split('.')[0]:a for a in CGi.index}
E['gcf']=E.num.map(num); E['ftp']=E.gcf.map(CGi.ftp_path); e=E.dropna(subset=['gcf','ftp']); print(len(E),len(e))
R=e.sample(frac=1,random_state=3).groupby('order').head(7); print(len(R),R.order.nunique()); E.to_pickle(N+'/kegg/E.pkl'); R.to_pickle(N+'/kegg/R.pkl')
open(N+'/src/keggfetch.py','w').write('''# gene-to-KO links (KEGG, under 2 requests per second) and RefSeq annotation (NCBI) of the reference genomes
import sys,os,time,urllib.request,urllib.error,pandas as pd,threading
D=sys.argv[1]; R=pd.read_pickle(D+'/R.pkl'); os.makedirs(D+'/ko',exist_ok=True); os.makedirs(D+'/gff',exist_ok=True)
def get(u,f,wait):
    if os.path.exists(f): return
    for i in range(4):
        try: b=urllib.request.urlopen(u,timeout=90).read(); open(f+'.t','wb').write(b); os.replace(f+'.t',f); break
        except urllib.error.HTTPError as e:
            if e.code in(400,404): break
            time.sleep(10)
        except Exception: time.sleep(10)
    time.sleep(wait)
def a():
    for o in R.index: get('https://rest.kegg.jp/link/ko/'+o,f'{D}/ko/{o}.txt',.5)
def b():
    for g,p in zip(R.gcf,R.ftp): p=p.replace('ftp://','https://').rstrip('/'); get(p+'/'+p.split('/')[-1]+'_genomic.gff.gz',f'{D}/gff/{g}.gff.gz',.35)
t=[threading.Thread(target=x) for x in (a,b)]; [x.start() for x in t]; [x.join() for x in t]; open(D+'/fetch.done','w').write('1')
''')
subprocess.Popen([sys.executable,N+'/src/keggfetch.py',N+'/kegg'],stdout=open(N+'/kegg/log','w'),stderr=subprocess.STDOUT,start_new_session=True)
for u in ('https://www.ebi.ac.uk/ena/portal/api/results?dataPortal=ena','https://ftp.sra.ebi.ac.uk/vol1/fastq/','https://tubic.org/doric/','https://tubic.org/deg/public/index.php','https://rebase.neb.com/rebase/rebase.html','https://www.mgc.ac.cn/VFs/download.htm'): print(u,t(u,150))


# ---- Learn which KEGG group each annotated product belongs to, and test it on genomes left out

PE={k:list(v_) for k,v_ in PE.items()}; pickle.dump((ess,PE,info,en_,ES),open(N+'/essential.pkl','wb'))
from isal import igzip
from urllib.parse import unquote
R=pd.read_pickle(N+'/kegg/R.pkl'); ga=lambda s,k:(lambda m:m.group(1) if m else '')(re.search('(?:^|;)'+k+'=([^;\n]*)',s))
def org_table(o,g):
    f1,f2=f'{N}/kegg/ko/{o}.txt',f'{N}/kegg/gff/{g}.gff.gz'
    if not(os.path.exists(f1) and os.path.exists(f2)): return None
    ko=collections.defaultdict(list); [ko[a.split(':',1)[1]].append(b.split(':')[1]) for a,b in (l.split('\t') for l in open(f1).read().strip().split('\n') if '\t' in l)]
    tag={}; out={}
    for l in igzip.open(f2,'rb').read().decode('latin1').split('\n'):
        w=l.split('\t')
        if len(w)<9: continue
        if w[2] in('gene','pseudogene'): lt=ga(w[8],'locus_tag'); tag[lt]=[lt]+[x for x in unquote(ga(w[8],'old_locus_tag')).split(',') if x]
        elif w[2]=='CDS' and 'pseudo=true' not in w[8]:
            lt=ga(w[8],'locus_tag'); out[lt]=(unquote(ga(w[8],'product')),ga(w[8],'gene'))
    rows=[]; hit=0
    for lt,(p,gn) in out.items():
        k=next((ko[x] for x in tag.get(lt,[lt]) if x in ko),None); hit+=k is not None; rows.append((p,gn,k))
    return rows,len(ko),hit
KT={}; t0=time.time()
for o,r in R.iterrows():
    if o in KT: continue
    x=org_table(o,r.gcf)
    if x: KT[o]=x
print(len(KT),round(time.time()-t0)); rec=pd.Series({o:x[2]/max(x[1],1) for o,x in KT.items()}); print('share of KEGG-assigned genes found by locus tag',rec.describe()[['25%','50%','75%']].round(3).to_dict(),(rec<.5).sum()); print('share of genes with a KO',pd.Series({o:x[2]/len(x[0]) for o,x in KT.items() if rec[o]>.8}).describe().round(3).to_dict())


# ---- Finish the KEGG mapping, check its accuracy, and compute repeats per KEGG pathway

for o,r in R.iterrows():
    if o not in KT:
        x=org_table(o,r.gcf)
        if x: KT[o]=x
good=[o for o in KT if KT[o][2]/max(KT[o][1],1)>=.8]; print(len(KT),'usable genomes',len(good),R.loc[good].order.nunique(),'orders')
def learn(orgs,minn=3,thr=.5):
    n=collections.Counter(); c=collections.defaultdict(collections.Counter)
    for o in orgs:
        for p,g,k in KT[o][0]:
            n[p]+=1
            for x in (k or ()): c[p][x]+=1
    return {p:[k for k,v_ in q.items() if v_>=thr*n[p]] for p,q in c.items() if n[p]>=minn and max(q.values())>=thr*n[p]}
rng=np.random.default_rng(4); ordl=np.array(sorted(R.loc[good].order.unique())); ho=set(rng.permutation(ordl)[:len(ordl)//5]); tr=[o for o in good if R.order[o] not in ho]; te=[o for o in good if R.order[o] in ho]; m1=learn(tr); a=b=c_=d_=0
for o in te:
    for p,g,k in KT[o][0]:
        q=m1.get(p); d_+=k is not None; a+=q is not None; b+=bool(q and k and set(q)&set(k)); c_+=bool(q and k)
print('held-out orders',len(ho),'genomes',len(te),'| assigned',a,'same KO as KEGG',round(b/a,3),'KEGG has other KO',round((c_-b)/a,3),'KEGG has none',round((a-c_)/a,3),'| of KEGG-assigned genes recovered',round(b/d_,3))
P2K=learn(good); P2K={pid[p]:k for p,k in P2K.items() if p in pid and p!='hypothetical protein'}; print('products',len(P2K),'share of panel genes with KO',round(fc[list(P2K)].sum()/fc.sum(),3))
# KEGG hierarchy
A_=B_=C_=None; H_=[]
for l in open(N+'/kegg/get_br_ko00001.txt'):
    if l[0]=='A': A_=l[1:].strip()
    elif l[0]=='B' and l.strip()!='B': B_=l[1:].strip()
    elif l[0]=='C': C_=l[1:].strip()
    elif l[0]=='D': H_.append((A_,B_,C_,l[1:].split()[0]))
H_=pd.DataFrame(H_,columns=['A','B','C','ko']); print(H_.groupby('A').ko.nunique()); print(H_[H_.A.str.startswith('09180')].groupby(['B','C']).ko.nunique().to_string())
pickle.dump((P2K,H_,good,{o:R.order[o] for o in good}),open(N+'/kegg/map.pkl','wb'))
print(open(N+'/reads/log').read()[-400:],len(open(N+'/reads/log').readlines()))


# ---- Repeats and chromosome position for KEGG pathways

MK=sparse.csr_matrix((np.ones(len(ij)),tuple(zip(*ij))),shape=(nX,len(names))); g_=np.asarray(MK.T@fc).ravel(); npz_=np.asarray((MK>0).sum(0)).ravel(); ok_=(g_>=15000)&(npz_>=4); MK=MK[:,np.flatnonzero(ok_)]; names=names[ok_].reset_index(drop=True); names['genes']=g_[ok_].astype(int); print(len(names),'genes in a KEGG pathway',round(fc[np.asarray(MK.sum(1)).ravel()>0].sum()/fc.sum(),3))
bpK=np.asarray((BPp@MK).todense()); EK=stack(enrich(MK,bpK),names.name.tolist()); LK=late(MK,names.name.tolist()); LK['q']=bh(LK.p)
def show():
    for l in ('G/C tract','5, 7 or 8 bp unit','A/T tract','6 or 9 bp unit','array'):
        q=EK[(EK['repeat']==l)&(EK.exp>=10)].sort_values('ratio'); s_=q[q.q<.05]; print(l,'tests',len(q),'up',(s_.ratio>1).sum(),'down',(s_.ratio<1).sum()); print('  UP ','; '.join(f'{a} {b:.2f} ({c:.2f}-{d:.2f};{o})' for a,b,c,d,o in s_[s_.ratio>1].iloc[::-1][['name','ratio','lo','hi','obs']].head(14).values)); print('  DN ','; '.join(f'{a} {b:.2f}' for a,b in s_[s_.ratio<1][['name','ratio']].head(9).values))
    s_=LK[LK.q<.05].sort_values('late_early'); print(len(LK),(LK.q<.05).sum()); print('early','; '.join(f'{a} {b:.2f}' for a,b in s_[s_.late_early<1][['name','late_early']].head(14).values)); print('late','; '.join(f'{a} {b:.2f}' for a,b in s_[s_.late_early>1][['name','late_early']].tail(14).values))
show(); pickle.dump((names,EK,LK),open(N+'/kegg/enr.pkl','wb'))


# ---- Relate KEGG pathway content to array number, and split restriction systems by type

drop_=names.name.str.contains('Plant hormone|Integrated stress|Tropane|Glucosinolate|Isoflav|Drug metab|Longevity|Platin'); kp=np.flatnonzero(~drop_.values); print('dropped',names.name[drop_].tolist())
MK=MK[:,kp]; names=names.iloc[kp].reset_index(drop=True); dup=names.name.duplicated(); names.loc[dup,'name']=names.name[dup]+' proteins'
bpK=np.asarray((BPp@MK).todense()); EK=stack(enrich(MK,bpK),names.name.tolist()); LK=late(MK,names.name.tolist()); LK['q']=bh(LK.p); print(len(names))
met=names.A.str.startswith('09100').values; mm_={n:bool(x) for n,x in zip(names.name,met)}; EK['metabolism']=EK.name.map(mm_); q=EK[EK.exp>=10]; print(q.assign(up=(q.q<.05)&(q.ratio>1),down=(q.q<.05)&(q.ratio<1)).groupby(['repeat','metabolism'])[['up','down','name']].agg({'up':'sum','down':'sum','name':'size'}).to_string()); print('median ratio',q.groupby(['repeat','metabolism']).ratio.median().unstack().round(2).to_string())
print('late/early sig',(LK.q<.05).sum(),((LK.q<.05)&(LK.late_early<1)).sum())
# restriction systems by type, from annotated names
rx={'Type I specificity':r'type I restriction.*(specificity|subunit S)|^restriction endonuclease subunit S$','Type I, other subunits':r'type I restriction.*(subunit [MR]|DNA methyl|endonuclease subunit R)|type I restriction-modification system (subunit M|endonuclease)|^HsdR|HsdM','Type II':r'type II (restriction|toxin-NO)|type II.*(methyltransferase|endonuclease)|BsuBI|DpnII|HindIII|EcoRV|NgoMIV|Sau3AI','Type III':r'type III restriction|type III.*(methyl|res subunit)|site-specific DNA-methyltransferase.*type III','Type IV':r'type IV restriction|McrB|McrC|Mrr','Phase-variable methylase, unspecified type':r'^site-specific DNA-methyltransferase$|^DNA adenine methylase$|DNA methyltransferase$'}
rmi={k:[i for i,p in enumerate(plist) if re.search(v_,p,re.I if k.startswith('Type I,') else 0)] for k,v_ in rx.items()}
for k,v_ in rmi.items(): print(k,len(v_),int(fc[v_].sum()),[plist[i] for i in sorted(v_,key=lambda i:-fc[i])[:5]])


# ---- Test KEGG pathway content against array number

s=src(279); exec(s[:s.index('def both(M')],globals()); s=src(280); exec(s[s.index('def both2('):s.index('CP2=both2(')],globals())
nf_=np.asarray(XF.sum(1)).ravel(); nn_=np.asarray(XN.sum(1)).ravel(); Fa=Fa[nf_[Fa.row.values.astype(int)]>0]; Na=Na[nn_[Na.row.values.astype(int)]>0]; Mk2=sparse.csr_matrix(MK[np.maximum(loc,0)].multiply(keep[:,None]))
CK=both2(Mk2,names.name.tolist()); pickle.dump((names,EK,LK,CK),open(N+'/kegg/enr.pkl','wb')); print(len(Fa),len(Na)); print(CK.groupby('outcome').agg(tested=('name','size'),repl=('replicated','sum'),passes=('passes','sum'),infl=('infl','first')).round(2).to_string()); print({oc:round(stats.spearmanr(g.b/g.se,g.b_new/g.se_new)[0],2) for oc,g in CK.groupby('outcome')}); print(CK[CK.replicated].sort_values(['outcome','bc'])[['outcome','name','b','p','b_new','p_new','qc']].round(4).to_string())


# ---- Repeats in restriction system types, defense systems and toxins

kod=dict(l.split('\t') for l in open(N+'/kegg/list_ko.txt').read().strip().split('\n')); K2P=collections.defaultdict(list); [K2P[k].append(p) for p,ks in P2K.items() for k in ks]
defk=H_[H_.C.str.startswith('02048')].ko.unique(); tab=[(k,kod.get(k,'')[:90],int(fc[K2P[k]].sum())) for k in defk if k in K2P]; print(*sorted(tab,key=lambda x:-x[2])[:45],sep='\n')
toxk=H_[H_.C.str.startswith('02042')].ko.unique(); print('toxins',[(kod[k][:50],int(fc[K2P[k]].sum())) for k in toxk if k in K2P])
print([ (plist[i],int(fc[i])) for i in range(len(plist)) if re.search(r'type III.*(methyl|restr|mod)',plist[i])][:20])


# ---- Measure repeats in each type of restriction system, using gene neighborhoods for type III

print(HC, GT.shape, GT[:3].tolist(), H1[:2].tolist())
grp=np.full(len(GT),-1,np.int8); fam_=GT[:,5].astype(int); setf=lambda ps:np.isin(fam_,list(ps)); GN=['Type I, specificity','Type I, methylase','Type I, nuclease','Type III, methylase','Type III, nuclease','Type II, cytosine methylase','Type II, nuclease','Type IV','Toxin–antitoxin','CRISPR–Cas']
t3=[i for i,p in enumerate(plist) if re.search(r'^type III restriction|HI_1054 family type III',p) and 'subunit M' not in p]+K2P['K01156']; t2n=[i for i,p in enumerate(plist) if re.search(r'type II restriction (endonuclease|enzyme)|family type II restriction',p)]
ta=[i for i,p in enumerate(plist) if re.search(r'toxin-antitoxin|^antitoxin|addiction module|mRNA interferase',p,re.I)]; cr=[i for i,p in enumerate(plist) if re.search(r'CRISPR',p)]
for j,ps in ((9,cr),(8,ta),(7,K2P['K19147']+K2P['K07452']),(6,t2n),(5,K2P['K00558']),(4,t3),(2,K2P['K01153']),(1,K2P['K03427']),(0,K2P['K01154'])): grp[setf(ps)]=j
mt=np.array([bool(re.search(r'methyltransferase|DNA methylase',p,re.I)) for p in plist]); r=np.flatnonzero(grp==4); n3=0
for d in (-2,-1,1,2):
    y=r+d; y_=y[(y>=0)&(y<len(GT))]; x_=r[(y>=0)&(y<len(GT))]; okk=(GT[y_,0]==GT[x_,0])&(GT[y_,1]==GT[x_,1])&(fam_[y_]>=0)&mt[np.maximum(fam_[y_],0)]; grp[y_[okk]]=3
print({GN[k]:int((grp==k).sum()) for k in range(10)}); print(collections.Counter(plist[i] for i in fam_[grp==3]).most_common(6))
gsc=HC.index('gs'); key=lambda g,r_,s_:(g.astype(np.int64)<<40)|(r_.astype(np.int64)<<32)|s_.astype(np.int64); kG=key(GT[:,0],GT[:,1],GT[:,2]); so=np.argsort(kG,kind='stable'); kh=key(H1[:,0],H1[:,1],H1[:,gsc]); ix=np.searchsorted(kG[so],kh); ix=np.minimum(ix,len(so)-1); hit=kG[so][ix]==kh; print('repeats placed on a gene',hit.mean()); hgrp=np.where(hit,grp[so[ix]],-1)
bpR=np.stack([np.bincount(GT[grp==k,0],weights=ln[grp==k],minlength=nG) for k in range(10)],1); TT={'G/C tract':H1[:,6]==1,'A/T tract':H1[:,6]==0,'2 or 4 bp unit':H1[:,6]==2,'5, 7 or 8 bp unit':H1[:,6]==4,'6 or 9 bp unit':H1[:,6]==5,'all frame-shifting':np.isin(H1[:,6],(0,1,2,4)),'array':(H1[:,4]>=5)&(H1[:,5]>=4)}; RM=[]
for l,s_ in TT.items():
    tot_=np.bincount(H1[s_,0],minlength=nG).astype(float); O=np.stack([np.bincount(H1[s_&(hgrp==k),0],minlength=nG) for k in range(10)],1); E_=tot_[:,None]*bpR/np.maximum(codg,1)[:,None]; w=np.minimum(1,20/np.maximum(tot_,1))[:,None]; A=np.zeros((no,10));B=np.zeros((no,10)); np.add.at(A,ordr,O*w); np.add.at(B,ordr,E_*w); Rr=(W@A+.25)/(W@B+.25)
    for k in range(10): RM.append((l,GN[k],int(O[:,k].sum()),E_[:,k].sum(),A[:,k].sum()/B[:,k].sum(),*np.percentile(Rr[:,k],[2.5,97.5])))
RM=pd.DataFrame(RM,columns='repeat group obs exp ratio lo hi'.split()); print(RM.assign(s=[f'{a:.2f} ({b:.2f}-{c:.2f}; {o})' for a,b,c,o in zip(RM.ratio,RM.lo,RM.hi,RM.obs)]).pivot(index='group',columns='repeat',values='s').reindex(GN).to_string()); pickle.dump((RM,GN),open(N+'/kegg/rm.pkl','wb'))


# ---- Compare weighted and unweighted ratios for the restriction subunits

x=RM[RM['repeat'].isin(['G/C tract','all frame-shifting'])&RM.group.str.startswith('Type|',na=False)|RM['repeat'].isin(['G/C tract','all frame-shifting'])].copy(); x['raw']=x.obs/x.exp; print(x[x.group.isin(gn)].round(2).to_string())
s_=TT['all frame-shifting']; tot_=np.bincount(H1[s_,0],minlength=nG); g3=np.flatnonzero(np.bincount(GT[grp==3,0],minlength=nG)); print('genomes with type III methylase',len(g3),'median repeats',np.median(tot_[g3]),'share over 1000',(tot_[g3]>1000).mean())
sm=tot_[g3]<=np.median(tot_[g3]); 
for nm_,gg in (('fewer repeats',g3[sm]),('more repeats',g3[~sm])):
    o=np.isin(H1[s_&(hgrp==3),0],gg).sum(); e=(tot_[gg]*bpR[gg,3]/codg[gg]).sum(); print(nm_,o,round(e,1),round(o/e,2))

