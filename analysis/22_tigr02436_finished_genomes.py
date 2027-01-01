# TIGR02436 in complete genomes: structures, neighbors, insertions, hairpins and STR loci (Fig. 3, Supplementary Figs. 18 to 20)
# Analysis steps in the order they were run. Paths start at the work folder named in STR_WORK.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Enumerate helical superfamilies

from urllib.parse import quote
import time, collections, pandas as pd
def js(u,n=3):
    for a in range(n):
        try: return json.loads(urllib.request.urlopen(u,timeout=90).read())
        except Exception as e: err=e; time.sleep(2)
    print('fail',u[:150],err)
B='https://www.ebi.ac.uk/pdbe/search/pdb/select?wt=json&'
r=js(B+'q='+quote('cath_code:1.*')+'&rows=0&facet=true&facet.field=cath_code&facet.limit=-1&facet.mincount=1')
print(r['response']['numFound'] if r else None)
fc=r['facet_counts']['facet_fields']['cath_code']; codes=[(c,n) for c,n in zip(fc[::2],fc[1::2]) if re.fullmatch(r'1\.\d+\.\d+\.\d+',str(c))]
print(len(codes),codes[:5]); print(collections.Counter(c.rsplit('.',2)[0] for c,n in codes).most_common(8))
r=js(B+'q='+quote('cath_code:"1.20.1440.60"')+'&rows=1'); print(sorted(k for k in r['response']['docs'][0] if re.search('cath|assem|chain|asym|uniprot|scop|homo|title|length',k)))
print({k:r['response']['docs'][0].get(k) for k in ('cath_code','cath_topology','assembly_type','struct_asym_id','chain_id','assembly_composition','uniprot_accession')})


# ---- Download representative chains

from concurrent.futures import ThreadPoolExecutor
D=FH+'/reps'; os.makedirs(D,exist_ok=True)
FL='&fl=pdb_id,struct_asym_id,uniprot_accession_best,molecule_name,title,resolution,organism_scientific_name,cath_topology,molecule_sequence_length'
def pick(c):
    k=8 if c.startswith('1.20.') else 1
    r=js(B+'q='+quote(f'cath_code:"{c}" AND resolution:[0 TO 3.5]')+'&rows=60&sort=resolution%20asc'+FL)
    if not r or not r['response']['docs']: r=js(B+'q='+quote(f'cath_code:"{c}"')+'&rows=20'+FL)
    out=[];seen=set()
    for d in (r or {'response':{'docs':[]}})['response']['docs']:
        u=str(d.get('uniprot_accession_best') or d['pdb_id'])
        if u in seen: continue
        seen.add(u); g=lambda q:(d.get(q) or [''])
        nm=g('molecule_name'); og=g('organism_scientific_name'); tp=g('cath_topology')
        f1=lambda v: str(v[0] if isinstance(v,list) else v)
        out.append(dict(code=c,pdb=d['pdb_id'],asym=f1(d['struct_asym_id']),name=f1(nm),title=d.get('title',''),res=d.get('resolution'),org=f1(og),topo=f1(tp),L=d.get('molecule_sequence_length')))
        if len(out)>=k: break
    return out
rf=FH+'/reps.csv'
if not os.path.exists(rf):
    with ThreadPoolExecutor(12) as ex: R=[x for o in ex.map(pick,[c for c,_ in codes]) for x in o]
    R=pd.DataFrame(R); R.to_csv(rf,index=False)
R=pd.read_csv(rf); R=R.drop_duplicates(['pdb','asym']); print(len(R),R.pdb.nunique(),R.code.nunique(),R.L.describe().round().to_dict(),flush=True)
def get(row):
    pdb,asym=row; f=f'{D}/{pdb}_{asym}.pdb'
    if os.path.exists(f): return 1
    try:
        t=None
        for a in range(3):
            try: t=urllib.request.urlopen(f'https://www.ebi.ac.uk/pdbe/entry-files/download/{pdb}.cif',timeout=120).read().decode('utf8','replace'); break
            except Exception as e: time.sleep(2)
        if t is None: return 0
        i=t.index('loop_\n_atom_site.'); lines=t[i:].split('\n')[1:]; cols=[]; j=0
        while lines[j].startswith('_atom_site.'): cols.append(lines[j].strip()[11:]); j+=1
        ix={c:q for q,c in enumerate(cols)}; out=[]; n=0; m0=None
        for l in lines[j:]:
            if l.startswith('#'): break
            w=l.split()
            if len(w)!=len(cols) or w[ix['group_PDB']]!='ATOM' or w[ix['label_asym_id']]!=asym or w[ix['label_alt_id']] not in ('.','A'): continue
            m=w[ix['pdbx_PDB_model_num']]; m0=m0 or m
            if m!=m0: break
            at=w[ix['label_atom_id']].strip('"')
            if at not in ('N','CA','C','O','CB'): continue
            n+=1
            out.append('ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           %s'%(n%99999,at,w[ix['label_comp_id']][:3],int(w[ix['label_seq_id']])%9999,float(w[ix['Cartn_x']]),float(w[ix['Cartn_y']]),float(w[ix['Cartn_z']]),min(999,float(w[ix['B_iso_or_equiv']])),at[0]))
        if len(out)<150: return 0
        open(f,'w').write('\n'.join(out)+'\nEND\n'); return 1
    except Exception as e: return 0
t0=time.time()
with ThreadPoolExecutor(12) as ex: ok=list(ex.map(get,R[['pdb','asym']].itertuples(index=False,name=None)))
print(sum(ok),'of',len(ok),round(time.time()-t0),'s')


# ---- Compare the solved members with Avd

import os,subprocess,re,json,itertools,numpy as np,pickle
from Bio.PDB import MMCIFParser,PDBIO,Select,NeighborSearch
from Bio.PDB.Polypeptide import protein_letters_3to1 as T1
FH=STR_WORK+'/.cache/ncbi/fhb'; P=FH+'/pdb'
AVC={'2gsc':'ABCDE','2rld':'ABCDE','4dwl':None,'8ub7':'BCDEF'}
S={}
for a in AVC:
    s=MMCIFParser(QUIET=True).get_structure(a,f'{P}/{a}.cif')[0]
    ch=AVC[a] or ''.join(c.id for c in s); S[a]=(s,ch)
    class Sel(Select):
        def accept_chain(self,c): return c.id in ch
        def accept_residue(self,r): return r.id[0]==' ' and 'CA' in r
    class S1(Sel):
        def accept_chain(self,c): return c.id==ch[0]
    io=PDBIO(); io.set_structure(s); io.save(f'{P}/{a}_pent.pdb',Sel()); io.save(f'{P}/{a}_mono.pdb',S1())
    best=max(ch,key=lambda c:sum('CA' in r for r in s[c])); 
def us(x,y,*o):
    t=subprocess.run(['USalign',x,y,*o],capture_output=True,text=True).stdout
    tm=[float(v) for v in re.findall(r'TM-score= ([\d.]+)',t)]; m=re.search(r'Aligned length= *(\d+), RMSD= *([\d.]+), Seq_ID=n_identical/n_aligned= *([\d.]+)',t); return tm[:2],m.groups() if m else None,t
print('monomers'); 
for a,b in itertools.combinations(['2gsc','2rld','4dwl','8ub7'],2):
    r=us(f'{P}/{a}_mono.pdb',f'{P}/{b}_mono.pdb'); q=us(f'{P}/{a}_pent.pdb',f'{P}/{b}_pent.pdb','-mm','1','-ter','0'); print(a,b,'chain TM',r[0],r[1],'| pentamer TM',q[0],q[1])
# contacts in the RNP
s,ch=S['8ub7']; info={}
prot=[c.id for c in s if c.id in ch]; rna=[c.id for c in s if c.id not in ch and any('P' in r for r in c)]; rt=[c.id for c in s if c.id not in ch and c.id not in rna and any('CA' in r for r in c)]; print('RNA chains',rna,'RT',rt)
aA=[x for c in rna for r in s[c] for x in r]; bA=[x for c in rt for r in s[c] if 'CA' in r for x in r]
nR,nT=NeighborSearch(aA),NeighborSearch(bA); con={}
for c in prot:
    for r in s[c]:
        if r.id[0]!=' ' or 'CA' not in r: continue
        dR=any(nR.search(x.coord,4.0) for x in r); dT=any(nT.search(x.coord,4.0) for x in r); dP=False
        k=(r.id[1],T1.get(r.resname,'X')); q=con.setdefault(k,[0,0]); q[0]+=dR; q[1]+=dT
print('RNA contacts',[f'{a}{n}x{v[0]}' for (n,a),v in sorted(con.items()) if v[0]]); print('RT contacts',[f'{a}{n}x{v[1]}' for (n,a),v in sorted(con.items()) if v[1]])
# map 2rld / 2gsc to Avd by chain structural alignment
def amap(x,y):
    t=us(x,y)[2].split('\n'); i=[k for k,l in enumerate(t) if l.startswith('(":" denotes')][0]; return t[i+1],t[i+2],t[i+3]
def nums(f): 
    o=[]
    for l in open(f):
        if l.startswith('ATOM') and l[12:16].strip()=='CA': o.append((int(l[22:26]),T1.get(l[17:20],'X')))
    return o
M={}
for a in ('2gsc','2rld'):
    A,m,Bq=amap(f'{P}/{a}_mono.pdb',f'{P}/8ub7_mono.pdb'); na=nums(f'{P}/{a}_mono.pdb'); nb=nums(f'{P}/8ub7_mono.pdb'); i=j=0; mp={}
    for x,k,y in zip(A,m,Bq):
        if x!='-' and y!='-' and k in ':.': mp[nb[j][0]]=na[i]
        i+=x!='-'; j+=y!='-'
    M[a]=mp; print(a); print(A);print(m);print(Bq)
print('Avd residue -> equivalents; RNA/RT copies')
for (n,a),v in sorted(con.items()):
    if v[0] or v[1] or n in (36,37,79,83,43): print(f'{a}{n}',v,{q:(lambda t:f'{t[1]}{t[0]}' if t else None)(M[q].get(n)) for q in M},end='; ')
pickle.dump(dict(con=con,M=M),open(FH+'/contacts.pkl','wb'))


# ---- Rank representatives with US-align

import subprocess,io
have=[f for f in os.listdir(D) if f.endswith('.pdb')]; R['f']=R.pdb+'_'+R.asym+'.pdb'; print('files',len(have),'of',len(R),'superfamilies',R[R.f.isin(have)].code.nunique(),'1.20 superfamilies',R[R.f.isin(have)&R.code.str.startswith('1.20.')].code.nunique())
open(FH+'/reps.lst','w').write('\n'.join(have)+'\n')
res={}
for q in ('2gsc','2rld'):
    t=subprocess.run(['USalign',f'{P}/{q}_mono.pdb','-dir2',D+'/',FH+'/reps.lst','-outfmt','2'],capture_output=True,text=True).stdout
    d=pd.read_csv(io.StringIO(t),sep='\t'); d.columns=['q','t','TMq','TMt','rmsd','id1','id2','idali','L1','L2','Lali']; d['f']=d.t.str.split('/').str[-1].str.split(':').str[0]
    d['TMmax']=d[['TMq','TMt']].max(axis=1); d['TMmin']=d[['TMq','TMt']].min(axis=1); res[q]=d.set_index('f')
a,b=res['2gsc'],res['2rld']; X=R.drop_duplicates('f').set_index('f').join(a[['TMq','TMt','rmsd','idali','L2','Lali']],how='inner').join(b[['TMq','TMt','rmsd','idali','Lali']],rsuffix='_r'); X['m']=(X.TMq+X.TMq_r)/2; X['mt']=(X.TMt+X.TMt_r)/2
X.to_csv(FH+'/usalign.csv')
print(X.m.describe().round(3).to_dict(),'>=0.5:',(X.m>=.5).sum(),'>=0.7',(X.m>=.7).sum())
pd.set_option('display.width',250); 
top=X.sort_values('m',ascending=False).drop_duplicates('code')
for f,r in top.head(32).iterrows(): print(f[:-4],r.code,round(r.m,2),round(r.mt,2),r.rmsd,round(r.idali,2),int(r.L2),'|',str(r['name'])[:55],'|',str(r.title)[:70],'|',r.org[:22])
print('both ways (small proteins)'); 
for f,r in X.assign(s=X[['m','mt']].min(axis=1)).sort_values('s',ascending=False).drop_duplicates('code').head(24).iterrows(): print(f[:-4],r.code,round(r.m,2),round(r.mt,2),int(r.L2),'|',str(r['name'])[:55],'|',str(r.title)[:70],'|',r.org[:22])


# ---- Read all loci and controls from the genomes (needs src/loci_mod.py)

import os,sys
W=STR_WORK; N=W+'/.cache/ncbi'
open(N+'/fhb/loci_mod.py','w').write(r'''
import os,re,gzip,time,pickle,random,urllib.request
FL=700
def dl(u):
    for a in range(4):
        try: return gzip.decompress(urllib.request.urlopen(u,timeout=120).read()).decode()
        except Exception as e: time.sleep(2+3*a); er=e
    raise er
def one(x):
    asm,fp,O=x; f=f'{O}/{asm}.pkl'
    if os.path.exists(f): return 1
    try:
        fp=fp.rstrip('/'); b=fp+'/'+fp.rsplit('/',1)[1]; g=dl(b+'_genomic.gff.gz'); s=dl(b+'_genomic.fna.gz')
        S={}
        for r in s.split('>')[1:]:
            h,q=r.split('\n',1); S[h.split(None,1)[0]]=q.replace('\n','').upper()
        cds=[];rr=[]
        for l in g.split('\n'):
            if '\tCDS\t' in l:
                w=l.split('\t'); d=dict(p.split('=',1) for p in w[8].split(';') if '=' in p)
                cds.append((w[0],int(w[3]),int(w[4]),w[6],d.get('product',''),d.get('locus_tag',''),d.get('protein_id',''),'pseudo' in d))
            elif '\trRNA\t' in l:
                w=l.split('\t'); p=re.search(r'product=([^;]*)',w[8]); rr.append((w[0],int(w[3]),int(w[4]),w[6],p.group(1) if p else ''))
        cds.sort(key=lambda c:(c[0],c[1])); out=[]; rnd=random.Random(1)
        fam=[i for i,c in enumerate(cds) if c[4]=='four helix bundle protein']
        ctl=[i for i in range(1,len(cds)-1) if 300<=cds[i][2]-cds[i][1]+1<=420 and cds[i][4]!='four helix bundle protein' and cds[i-1][0]==cds[i][0]==cds[i+1][0] and cds[i-1][3]==cds[i][3]==cds[i+1][3] and 'transpos' not in cds[i][4]]
        ctl=rnd.sample(ctl,min(len(ctl),2*len(fam)))
        for kind,ii in (('fam',fam),('ctl',ctl)):
            for i in ii:
                c=cds[i]; q=S[c[0]]; a=c[1]-1; e=c[2]
                nb=[cds[j] if 0<=j<len(cds) and cds[j][0]==c[0] else None for j in (i-2,i-1,i+1,i+2)]
                inr=[r for r in rr if r[0]==c[0] and r[1]<=c[1] and r[2]>=c[2]]
                near=[r for r in rr if r[0]==c[0] and r[1]-1000<=c[2] and r[2]+1000>=c[1]]
                lo=max(0,a-FL); out.append(dict(kind=kind,cds=c,nb=nb,inr=inr,nearr=near,seq=q[lo:e+FL],off=a-lo,glen=e-a,clen=len(q)))
        pickle.dump(dict(asm=asm,out=out,n23=sum('23S' in r[4] for r in rr)),open(f,'wb')); return 1
    except Exception as e: return repr(e)[:90]
''')
sys.path.insert(0,N+'/fhb'); import loci_mod
import time,pickle,numpy as np,multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
O=N+'/fhb/loci'; os.makedirs(O,exist_ok=True)
z=np.load(N+'/panelgenes.npz'); GT=z['GT']; panel=z['panel']; gs=np.unique(GT[GT[:,5]==1978,0]); del GT
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']; ft=Q.ftp_path.reindex(panel)
L=[(str(panel[g]),ft.iloc[g].replace('ftp://','https://'),O) for g in gs]; del Q
t0=time.time(); res=[]
with ProcessPoolExecutor(10,mp_context=mp.get_context('fork')) as ex:
    for k,r in enumerate(ex.map(loci_mod.one,L,chunksize=2)):
        res.append(r)
        if k%200==0: print(k,round(time.time()-t0),r,flush=True)
print(sum(r==1 for r in res),len(res),[r for r in res if r!=1][:5],round(time.time()-t0))


# ---- Insertion test on named neighbors

import os,re,collections,pickle,numpy as np,pandas as pd
N=STR_WORK+'/.cache/ncbi'
z=np.load(N+'/panelgenes.npz'); pl=z['pl']; GT=z['GT']; panel=z['panel']
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q'].reindex(panel); 
fam=Q['family'].values if 'family' in Q else None; order=Q['order'].values; genus=Q['genus'].values
print([c for c in Q.columns if c in('phylum','class','order','family','genus','species')])
GT=GT[np.lexsort((GT[:,2],GT[:,1],GT[:,0]))]; n=len(GT)
g,ri,st,pi=GT[:,0],GT[:,1],GT[:,4],GT[:,5]; ln=GT[:,3]-GT[:,2]+1
P=len(pl)
# directed adjacent pairs (upstream product, downstream product), same strand
a=np.arange(n-1); s=(g[a]==g[a+1])&(ri[a]==ri[a+1])&(st[a]==st[a+1]); a=a[s]; plus=st[a]==1
U=np.where(plus,pi[a],pi[a+1]).astype(np.int64); D=np.where(plus,pi[a+1],pi[a]).astype(np.int64); key=U*P+D; kg=g[a]; gap=GT[a+1,2]-GT[a,3]-1
of=pd.factorize(fam if fam is not None else order)[0]; og=pd.factorize(genus)[0]
O=np.argsort(key,kind='stable'); ks=key[O]; kgs=kg[O]; gps=gap[O]
hyp=np.array([bool(re.search(r'hypothetical|DUF\d|^domain|uncharacter|domain-containing protein$|family protein$|transpos',p)) for p in pl])
C=set(range(0))
def pairs(ix):
    ix=ix[(ix>0)&(ix<n-1)]; ok=(g[ix-1]==g[ix])&(g[ix+1]==g[ix])&(ri[ix-1]==ri[ix])&(ri[ix+1]==ri[ix])&(st[ix-1]==st[ix])&(st[ix+1]==st[ix]); tot=len(ix); ix=ix[ok]; pp=st[ix]==1
    u=np.where(pp,pi[ix-1],pi[ix+1]); d=np.where(pp,pi[ix+1],pi[ix-1]); k=~hyp[u]&~hyp[d]&(u!=pi[ix])&(d!=pi[ix]); return tot,ok.mean(),ix[k],u[k].astype(np.int64),d[k].astype(np.int64)
def test(ix):
    tot,sm,ix,u,d=pairs(ix); e=[];eg=[];ng=[]
    k=u*P+d; lo=np.searchsorted(ks,k,'left'); hi=np.searchsorted(ks,k,'right')
    for i,l,h in zip(ix,lo,hi):
        kk=kgs[l:h]; m=(of[kk]==of[g[i]])&(kk!=g[i])&(of[g[i]]>=0); e.append(len(np.unique(kk[m]))); eg.append(np.median(gps[l:h][m]) if m.any() else np.nan)
    return tot,sm,len(ix),np.array(e),np.array(eg),ix,u,d
F=np.flatnonzero(pi==1978); r=test(F); fams=np.unique(g[F])
tax=np.bincount(of[of>=0]); 
rng=np.random.default_rng(1); bg=np.flatnonzero(np.isin(g,fams)&(ln>=300)&(ln<=420)&(pi!=1978)); 
# match genomes: weights by copies
w=np.bincount(g[F],minlength=len(panel)); pick=[]
order_=np.argsort(g[bg],kind='stable'); bgs=bg[order_]; lo=np.searchsorted(g[bgs],np.arange(len(panel)),'left'); hi=np.searchsorted(g[bgs],np.arange(len(panel)),'right')
for q in fams: pick.append(rng.choice(bgs[lo[q]:hi[q]],min(5*w[q],hi[q]-lo[q]),replace=False))
b=test(np.concatenate(pick))
for lab,x in (('family',r),('control',b)):
    ts=np.array([tax[of[g[i]]]-1 for i in x[5]]); m=ts>=5
    print(lab,'n',x[0],'same strand both sides',round(x[1],3),'named flanks',x[2],'| in tax families >=6 genomes',m.sum(),': empty site in >=1 relative',np.mean(x[3][m]>0).round(3),'median share of relatives with empty site',np.mean((x[3]/np.maximum(ts,1))[m]).round(3),'empty-site gap median',np.nanmedian(x[4][m]))
pp=collections.Counter((str(pl[a]),str(pl[c])) for a,c in zip(r[6],r[7])); print(len(pp)); 
for k,v in pp.most_common(25): print(v,k)
phy=Q.phylum.values
print(collections.Counter(phy[g[i]] for i in r[5]).most_common(8))
pickle.dump(dict(r=r,b=b,g_r=g[r[5]],g_b=g[b[5]]),open(N+'/fhb/insert.pkl','wb'))


# ---- Helpers for hairpins and arrays

import os,re,glob,pickle,subprocess,ctypes,collections,numpy as np,pandas as pd
N=STR_WORK+'/.cache/ncbi'; FH=N+'/fhb'
open(FH+'/ir.c','w').write(r'''
#include <string.h>
// local alignment of U (5'->3') with reverse of V: base pairing. returns score; out: ui,uj (start,end in U), vi,vj (in V), pairs, len
static int pr(char a,char b){ if((a=='A'&&b=='T')||(a=='T'&&b=='A')||(a=='G'&&b=='C')||(a=='C'&&b=='G'))return 2; if((a=='G'&&b=='T')||(a=='T'&&b=='G'))return 0; return -3;}
int ir(const char*U,int n,const char*V,int m,int*o){ static int H[405][405]; static unsigned char T[405][405]; int best=0,bi=0,bj=0;
 for(int i=0;i<=n;i++)H[i][0]=0; for(int j=0;j<=m;j++)H[0][j]=0;
 for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){int d=H[i-1][j-1]+pr(U[i-1],V[m-j]);int u=H[i-1][j]-5;int l=H[i][j-1]-5;int h=0;unsigned char t=0; if(d>h){h=d;t=1;} if(u>h){h=u;t=2;} if(l>h){h=l;t=3;} H[i][j]=h;T[i][j]=t; if(h>best){best=h;bi=i;bj=j;}}
 int i=bi,j=bj,p=0,L=0; while(i>0&&j>0&&T[i][j]){ L++; if(T[i][j]==1){ if(pr(U[i-1],V[m-j])>0)p++; i--;j--;} else if(T[i][j]==2)i--; else j--; }
 o[0]=i;o[1]=bi;o[2]=m-bj;o[3]=m-j;o[4]=p;o[5]=L; return best;}
''')
subprocess.run(f'gcc -O3 -march=native -shared -fPIC -o {FH}/ir.so {FH}/ir.c',shell=True,check=True)
lib=ctypes.CDLL(FH+'/ir.so')
def ir(U,V):
    o=(ctypes.c_int*6)(); s=lib.ir(U.encode(),len(U),V.encode(),len(V),o); return (s,)+tuple(o)
cmp=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(cmp)[::-1]
AR=re.compile(r'(?=(([ACGT]{5,9}?)\2{3,}))')
def arr(s):
    out=[];e=-1
    for m in AR.finditer(s):
        if m.start()<e: continue
        u=m.group(2)
        if len(set(u))<2 or any(len(u)%k==0 and u==u[:k]*(len(u)//k) for k in (1,2,3,4)): continue
        out.append((m.start(),m.start()+len(m.group(1)),u)); e=out[-1][1]
    return out
def load():
    R=[]
    for f in glob.glob(FH+'/loci/*.pkl'):
        d=pickle.load(open(f,'rb'))
        for x in d['out']:
            c=x['cds']; s=x['seq']; a,b=x['off'],x['off']+x['glen']; L,Rr=x['nb'][1],x['nb'][2]
            gl=c[1]-L[2]-1 if L else a; gr=Rr[1]-c[2]-1 if Rr else len(s)-b
            sl=L and L[3]==c[3]; sr=Rr and Rr[3]==c[3]; pu,pd_=(L,Rr)
            if c[3]=='-': s=rc(s); a,b=len(s)-b,len(s)-a; gl,gr=gr,gl; sl,sr=sr,sl; pu,pd_=pd_,pu
            R.append((d['asm'],x['kind'],c[5],c[7],s,a,b,gl,gr,bool(sl),bool(sr),pu[4] if pu else '',pd_[4] if pd_ else '',len(x['inr']),';'.join(r[4] for r in x['inr']),d['n23'],c[6]))
    return pd.DataFrame(R,columns=['asm','kind','lt','ps','s','a','b','gu','gd','su','sd','pu','pd','inr','inrp','n23','pid'])
T=load(); print(T.asm.nunique(),T.kind.value_counts().to_dict(),'inside rRNA gene',T.groupby('kind').inr.sum().to_dict(),T[T.inr>0].inrp.value_counts().head(4).to_dict())
W=150
def feats(t):
    r=[]
    for s,a,b in zip(t.s,t.a,t.b): U=s[max(0,a-W):a]; V=s[b:b+W]; r.append(ir(U,V)+(len(U),len(V)))
    return pd.DataFrame(r,columns=['irs','u0','u1','v0','v1','pairs','L','lu','lv'],index=t.index)
T=T.join(feats(T)); rng=np.random.default_rng(0)
# shuffled partner: own upstream with another copy/gene's downstream from the same genome kind
F=T[(T.kind=='fam')&(T.ps==False)]; 
print('IR score fam',F.irs.describe().round(1).to_dict()); print('ctl',T[T.kind=='ctl'].irs.describe().round(1).to_dict())
perm=F.sample(frac=1,random_state=1); sh=[ir(s1[max(0,a-W):a],s2[b:b+W])[0] for s1,a,s2,b in zip(F.s,F.a,perm.s,perm.b)]; print('shuffled',pd.Series(sh).describe().round(1).to_dict())
for th in (24,30,40): print(th,(F.irs>=th).mean().round(3),(T[T.kind=='ctl'].irs>=th).mean().round(3),np.mean(np.array(sh)>=th).round(3))
g=F[F.irs>=30]; print('pairs',g.pairs.describe().round().to_dict(),'dist IR start to gene',(g.lu-g.u0).describe().round().to_dict(),'gene end to IR end',g.v1.describe().round().to_dict())
print('gap up',F.gu.describe().round().to_dict(),'gap dn',F.gd.describe().round().to_dict())


# ---- Array placement

T=load(); T=T.join(feats(T)); F=T[(T.kind=='fam')&(~T.ps)].copy(); C=T[(T.kind=='ctl')&(~T.ps)].copy(); print(T.asm.nunique(),len(F),len(C))
def arrays(t):
    n=[];det=[]
    for i,(s,a,b,gu,gd,u0,u1,v0,v1,irs,lu) in enumerate(zip(t.s,t.a,t.b,t.gu,t.gd,t.u0,t.u1,t.v0,t.v1,t.irs,t.lu)):
        A=arr(s); k=0
        for x,y,u in A:
            side=None
            if y<=a+3 and x>=a-min(300,max(gu,0))-3: side='up'
            elif x>=b-3 and y<=b+min(300,max(gd,0))+3: side='dn'
            elif x>=a and y<=b: side='gene'
            if side is None: continue
            if side!='gene': k+=1
            pos=''
            if irs>=30 and side=='up':
                o0=a-lu+u0;o1=a-lu+u1; pos='outside' if y<=o0+3 else ('arm' if x<o1-3 else 'inside')
            if irs>=30 and side=='dn':
                o0=b+v0;o1=b+v1; pos='outside' if x>=o1-3 else ('arm' if y>o0+3 else 'inside')
            det.append((i,side,pos,u,(y-x)/len(u),x-a if side=='up' else x-b))
        n.append(k)
    return np.array(n),pd.DataFrame(det,columns=['i','side','pos','unit','copies','rel'])
nf,df_=arrays(F); nc,dc=arrays(C)
print('with array in the gaps: fam',(nf>0).mean().round(4),(nf>0).sum(),'ctl',(nc>0).mean().round(4),(nc>0).sum()); print('bp of gap',(F.gu.clip(0,300)+F.gd.clip(0,300)).sum(),(C.gu.clip(0,300)+C.gd.clip(0,300)).sum(),'arrays',len(df_[df_.side!='gene']),len(dc[dc.side!='gene']))
print('sides',df_.side.value_counts().to_dict(),'pos',df_[df_.pos!=''].groupby('side').pos.value_counts().to_dict())
print('ctl sides',dc.side.value_counts().to_dict())
canon=lambda u:min(min(u[i:]+u[:i] for i in range(len(u))),min(rc(u)[i:]+rc(u)[:i] for i in range(len(u))))
df_['cu']=df_.unit.map(canon); print(df_[df_.side!='gene'].cu.value_counts().head(12).to_dict(), 'unit len',df_[df_.side!='gene'].unit.str.len().value_counts().to_dict())
print('up rel',df_[df_.side=='up'].rel.describe().round().to_dict(),'dn rel',df_[df_.side=='dn'].rel.describe().round().to_dict())
F['narr']=nf; print('IR score by array',F.groupby(F.narr>0).irs.median().to_dict()); 
g=F[(F.irs>=30)&F.su&F.sd]
out=(g.gu-(g.lu-g.u0)).clip(-100,1000)+(g.gd-g.v1).clip(-100,1000); print('bases left outside arms, both sides',out.describe().round().to_dict(),'element length',((g.lu-g.u0)+(g.b-g.a)+g.v1).describe().round().to_dict())
# by phylum
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']; F['ph']=Q.phylum.reindex(F.asm).values; F['ge']=Q.genus.reindex(F.asm).values
C['ph']=Q.phylum.reindex(C.asm).values
print(pd.concat([F.groupby('ph').agg(n=('irs','size'),ir=('irs',lambda x:(x>=30).mean()),arr=('narr',lambda x:(x>0).mean()),gen=('ge','nunique')),C.groupby('ph').agg(ctl=('irs',lambda x:(x>=30).mean()))],axis=1).sort_values('n',ascending=False).head(12).round(3))


# ---- Partner arrays

def partner(t,det,seed=0):
    r=[];d=det[det.side!='gene']; rg=np.random.default_rng(seed)
    def opp(x,side): return x.s[x.b:x.b+300][:max(0,min(300,x.gd))] if side=='up' else x.s[max(0,x.a-max(0,min(300,x.gu))):x.a]
    for i,side,u,cp in zip(d.i,d.side,d.unit,d.copies):
        x=t.iloc[i]; y=t.iloc[rg.integers(len(t))]; oth=opp(x,side); ro=opp(y,side)
        r.append((i,side,u,cp,run(oth,rc(u))[0],run(oth,u)[0],run(ro,rc(u))[0]))
    return pd.DataFrame(r,columns=['i','side','unit','cp','rcp','same','rand'])
pf=partner(F,df_); pc=partner(C,dc)
for lab,p in (('fam',pf),('ctl',pc)): print(lab,len(p),'complement >=2 copies opposite',(p.rcp>=2).mean().round(3),'>=4',(p.rcp>=4).mean().round(3),'same-strand unit >=2',(p.same>=2).mean().round(3),'random partner >=2',(p.rand>=2).mean().round(3))
from scipy.stats import spearmanr
q=pf[pf.rcp>=2]; u=q.drop_duplicates('i'); print('loci',len(u),'copies this side vs other',spearmanr(u.cp,u.rcp),'median diff',(u.cp-u.rcp).median(),u.cp.describe().round(1).to_dict())
print('loci with array:',pf.i.nunique(),'with complement >=2:',q.i.nunique(), 'genera',F.iloc[q.i.unique()].ge.nunique(),'phyla',F.iloc[q.i.unique()].ph.nunique())
ex=q.sort_values('cp',ascending=False).drop_duplicates('i').head(14)
for _,r in ex.iterrows():
    x=F.iloc[r.i]; print(x.asm,Q.organism_name.get(x.asm),x['lt'],'|',x.pu,'|',x.pd,'|',r.side,r.unit,round(r.cp,1),round(r.rcp,1),'IR',x.irs)


# ---- Final tests

from scipy.stats import spearmanr
T=load(); T=T.join(feats(T)); T['ph']=Q.phylum.reindex(T.asm).values; T['gen']=Q.genus.reindex(T.asm).values
print('all',T.kind.value_counts().to_dict(),'pseudo fam',T[T.kind=='fam'].ps.sum())
F=T[(T.kind=='fam')&(~T.ps)].reset_index(drop=True); C=T[(T.kind=='ctl')&(~T.ps)].reset_index(drop=True)
print('genomes',F.asm.nunique(),'genera',F.gen.nunique(),'phyla',F.ph.nunique(),'n',len(F),len(C),'both sides same strand',(F.su&F.sd).mean().round(3))
nf,df_=arrays(F); nc,dc=arrays(C); F['na']=nf; C['na']=nc
rg=np.random.default_rng(1)
def gboot(fn,t1,t2,B=1000):
    g=[x for x in t1.gen.dropna().unique()]; a1={k:v for k,v in t1.groupby('gen')[['x','n']].sum().iterrows()}; a2={k:v for k,v in t2.groupby('gen')[['x','n']].sum().iterrows()}
    A=np.array([[*a1.get(k,(0,0)),*a2.get(k,(0,0))] for k in g],float); r=[]
    for _ in range(B): s=A[rg.integers(0,len(g),len(g))].sum(0); r.append((s[0]/s[1],s[2]/s[3],(s[0]/s[1])/max(s[2]/s[3],1e-9)))
    s=A.sum(0); return s[0]/s[1],s[2]/s[3],(s[0]/s[1])/(s[2]/s[3]),np.percentile(np.array(r),[2.5,97.5],axis=0).round(4).tolist()
for lab,f in (('IR>=30',lambda t:(t.irs>=30)),('array in gaps',lambda t:(t.na>0))):
    a=F.assign(x=f(F).astype(int),n=1); b=C.assign(x=f(C).astype(int),n=1); print(lab,(np.round(gboot(None,a,b)[:3],4)),gboot(None,a,b)[3])
perm=F.sample(frac=1,random_state=1); print('shuffled partner IR>=30',np.mean([ir(s1[max(0,a-W):a],s2[b:b+W])[0]>=30 for s1,a,s2,b in zip(F.s,F.a,perm.s,perm.b)]).round(4))
g=F[(F.irs>=30)]; el=(g.lu-g.u0)+(g.b-g.a)+g.v1; print('paired bases',g.pairs.quantile([.25,.5,.75]).tolist(),'element length',el.quantile([.25,.5,.75]).tolist(),'n',len(g),'genera',g.gen.nunique(),'phyla',g.ph.nunique())
d=df_[(df_.side!='gene')]; dd=d[d.pos!='']; print('arrays in gaps',len(d),'loci',d.i.nunique(),'at loci with hairpin',len(dd),dd.pos.value_counts().to_dict())
# arm coverage of the gaps at these loci (<=300 bp a side)
li=g.index; gapbp=(g.gu.clip(0,300)+g.gd.clip(0,300)).sum(); arm=((g.u1-g.u0)+(g.v1-g.v0)).sum(); print('arms cover',round(arm/gapbp,3),'of gap bases; arrays in arms',round((dd.pos=='arm').mean(),3))
print('loci with array: hairpin share',(F[F.na>0].irs>=30).mean().round(3),'without',(F[F.na==0].irs>=30).mean().round(3))
pf=partner(F,df_); pc=partner(C,dc)
for lab,p in (('fam',pf),('ctl',pc)): print(lab,len(p),'opp complement >=2',(p.rcp>=2).mean().round(3),(p.rcp>=2).sum(),'>=4',(p.rcp>=4).mean().round(3),'same unit >=2',(p.same>=2).mean().round(3),'random locus',(p.rand>=2).mean().round(3))
q=pf[pf.rcp>=2]; Lq=F.iloc[q.i.unique()]; print('loci with complementary arrays',len(Lq),'genera',Lq['gen'].nunique(),'phyla',Lq.ph.nunique())
print('unit len fam',d.unit.str.len().value_counts().to_dict(),'copies',d.copies.describe().round(1).to_dict())
ex=q.sort_values('rcp',ascending=False).drop_duplicates('i').head(25)
for _,r in ex.iterrows():
    x=F.iloc[r.i]; print(x.asm,Q.organism_name.get(x.asm),x['lt'],'|',x.pu[:40],'|',x.pd[:40],'|',r.side,r.unit,round(r.cp,1),round(r.rcp,1),'IR',x.irs)
F.to_pickle(FH+'/F.pkl'); C.to_pickle(FH+'/C.pkl'); d.to_pickle(FH+'/arr.pkl'); pf.to_pickle(FH+'/pf.pkl')


# ---- Fetch relatives without the gene

import os,sys,re,pickle,collections,time,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
N=STR_WORK+'/.cache/ncbi'; FH=N+'/fhb'; sys.path.insert(0,FH)
z=np.load(N+'/panelgenes.npz'); pl=z['pl']; GT=z['GT']; panel=z['panel']; Q=pickle.load(open(N+'/final2.pkl','rb'))['Q'].reindex(panel); genus=Q.genus.values
og=pd.factorize(genus)[0]
GT=GT[np.lexsort((GT[:,2],GT[:,1],GT[:,0]))]; g=GT[:,0]
F=pd.read_pickle(FH+'/F.pkl'); F=F[(F.irs>=30)&F.su&F.sd]; F['pl']=F.pu+'|'+F.pd
bad=re.compile('hypothetical|DUF|transpos|family protein$|domain-containing')
F=F[~F.pu.str.contains(bad)&~F.pd.str.contains(bad)]; ix={p:i for i,p in enumerate(pl)}; gi={p:i for i,p in enumerate(panel)}
a=np.arange(len(GT)-1); s=(g[a]==g[a+1])&(GT[a,1]==GT[a+1,1])&(GT[a,4]==GT[a+1,4]); a=a[s]; pls=GT[a,4]==1; U=np.where(pls,GT[a,5],GT[a+1,5]).astype(np.int64); D=np.where(pls,GT[a+1,5],GT[a,5]).astype(np.int64); key=U*len(pl)+D
o=np.argsort(key,kind='stable'); ks=key[o]; kg=g[a][o]
cand=[]
for r in F.itertuples():
    if r.pu not in ix or r.pd not in ix: continue
    k=ix[r.pu]*len(pl)+ix[r.pd]; h=np.unique(kg[np.searchsorted(ks,k,'left'):np.searchsorted(ks,k,'right')]); i=gi[r.asm]; h=h[(og[h]==og[i])&(h!=i)&(og[i]>=0)]
    for e in h[:12]: cand.append((r.Index,r.asm,r.gen,r.pu,r.pd,panel[e]))
c=pd.DataFrame(cand,columns=['fi','asm','gen','pu','pd','emp']); print('loci with an empty congener',c.fi.nunique(),'genera',c.gen.nunique(),'of',len(F))
# greedy: per genus choose few empties covering most loci
sel=[]
for ge,x in c.groupby('gen'):
    left=set(x.fi)
    for _ in range(3):
        if not left: break
        v=x[x.fi.isin(left)].groupby('emp').fi.nunique(); e=v.idxmax(); sel.append(e); left-=set(x[x.emp==e].fi)
sel=list(dict.fromkeys(sel)); print('empties to fetch',len(sel)); need=c[c.emp.isin(sel)]
del GT,ks,kg,key,o,U,D,a
import loci_mod
rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def one(e):
    f=f'{FH}/emp/{e}.pkl'
    if os.path.exists(f): return 1
    try:
        fp=Q.ftp_path[e].replace('ftp://','https://').rstrip('/'); b=fp+'/'+fp.rsplit('/',1)[1]; gg=loci_mod.dl(b+'_genomic.gff.gz'); s=loci_mod.dl(b+'_genomic.fna.gz'); S={}
        for r in s.split('>')[1:]:
            h,q=r.split('\n',1); S[h.split(None,1)[0]]=q.replace('\n','').upper()
        cds=[]
        for l in gg.split('\n'):
            if '\tCDS\t' in l:
                w=l.split('\t'); d=dict(p.split('=',1) for p in w[8].split(';') if '=' in p); cds.append((w[0],int(w[3]),int(w[4]),w[6],d.get('product','')))
        cds.sort(key=lambda c:(c[0],c[1])); want={(p,q) for p,q in need[need.emp==e][['pu','pd']].itertuples(index=False)}; out=[]
        for x,y in zip(cds,cds[1:]):
            if x[0]!=y[0] or x[3]!=y[3]: continue
            pr=(x[4],y[4]) if x[3]=='+' else (y[4],x[4])
            if pr in want:
                lo=max(0,x[2]-300); q=S[x[0]][lo:y[1]-1+300]; ga=x[2]-lo; gb=y[1]-1-lo
                if x[3]=='-': q=rc(q); ga,gb=len(q)-gb,len(q)-ga
                out.append((*pr,q,ga,gb))
        pickle.dump(out,open(f,'wb')); return 1
    except Exception as ex: return repr(ex)[:80]
os.makedirs(FH+'/emp',exist_ok=True); t=time.time()
sel=sel[:260]
with ThreadPoolExecutor(4) as ex: r=list(ex.map(one,sel))
print(sum(x==1 for x in r),[x for x in r if x!=1][:3],round(time.time()-t)); need.to_pickle(FH+'/need.pkl')


# ---- Align filled and empty sites

B=B.rename(columns={'ge':'genus'})
def ends(B,th):
    g=B[B.sc>=th].sort_values('sc',ascending=False).drop_duplicates('fi').copy(); g['ins']=g.j1-g.j0; x=F.loc[g.fi]; k=120; off=(x.a-x.gu-k).values
    g['d0']=g.j0.values-((x.a-x.lu+x.u0).values-off); g['d1']=g.j1.values-((x.b+x.v1).values-off); g['gene0']=(x.a.values-off)-g.j0.values; g['gene1']=g.j1.values-(x.b.values-off); return g
for th in (.45,.6,.75):
    g=ends(B,th); print('##',th,len(g),'genera',g.genus.nunique(),'phyla',F.loc[g.fi].ph.nunique(),'inserted length q',g.ins.quantile([.05,.25,.5,.75,.95]).tolist(),'whole gene inside insert',np.mean((g.gene0>0)&(g.gene1>0)).round(3))
    print('start-hairpin',g.d0.quantile([.1,.25,.5,.75,.9]).tolist(),'end-hairpin',g.d1.quantile([.1,.25,.5,.75,.9]).tolist(),'both within 10',np.mean((abs(g.d0)<=10)&(abs(g.d1)<=10)).round(3),'within 20',np.mean((abs(g.d0)<=20)&(abs(g.d1)<=20)).round(3))
    print('empty gap',(g.gb-g.ga).median(),'insertion point after upstream stop',(g.c-120).quantile([.25,.5,.75]).tolist(),'before next start',(g.n-120-g.c).quantile([.25,.5,.75]).tolist())
g=ends(B,.6); g.to_pickle(FH+'/bound.pkl')
for r in g.head(16).itertuples():
    y=F.loc[r.fi]; print(round(r.sc,2),Q.organism_name.get(r.asm),'vs',Q.organism_name.get(r.emp),'|',y.pu[:28],'/',y.pd[:28],'ins',r.ins,'d',r.d0,r.d1,'arr',y.na, r.E[max(0,r.c-10):r.c]+'^'+r.E[r.c:r.c+10], r.L[max(0,r.j0-6):r.j0]+'>'+r.L[r.j0:r.j0+14], r.L[r.j1-14:r.j1]+'<'+r.L[r.j1:r.j1+6])
# target duplication: does the sequence just after j0 equal that just after j1
w=[]
for r in g.itertuples():
    t=0
    while t<30 and r.j1+t<len(r.L) and r.L[r.j0+t]==r.L[r.j1+t]: t+=1
    u=0
    while u<30 and r.L[r.j0-1-u]==r.L[r.j1-1-u]: u+=1
    w.append(t+u)
print('direct repeat at ends',pd.Series(w).value_counts().sort_index().head(12).to_dict())


# ---- Fold elements and add intervals

import os,pickle,subprocess,numpy as np,pandas as pd
N=STR_WORK+'/.cache/ncbi'; FH=N+'/fhb'
F=pd.read_pickle(FH+'/F.pkl'); C=pd.read_pickle(FH+'/C.pkl')
def fold(t,seed,n=250):
    t=t[(t.gu.between(20,150))&(t.gd.between(20,150))]; t=t.groupby('gen').sample(1,random_state=seed); t=t.sample(min(n,len(t)),random_state=seed)
    s=[x[a-gu:b+gd] for x,a,b,gu,gd in zip(t.s,t.a,t.b,t.gu,t.gd)]; r=subprocess.run(['RNAfold','--noPS','-j2'],input='\n'.join(s),capture_output=True,text=True).stdout.split('\n')
    o=[]
    for k,(gu,gd,q) in enumerate(zip(t.gu,t.gd,s)):
        st=r[2*k+1].split(' ')[0]; stack=[];p=0
        for i,c in enumerate(st):
            if c=='(': stack.append(i)
            elif c==')': j=stack.pop(); p+= (j<gu and i>=len(q)-gd)
        o.append(p)
    return np.array(o),len(t)
a,na=fold(F,1); b,nb=fold(C,1); print('one locus per genus',na,nb,'pairs joining the two gaps: fam median',np.median(a),'ctl',np.median(b),'>=15 pairs',np.mean(a>=15).round(3),np.mean(b>=15).round(3))
D=pickle.load(open(FH+'/insert.pkl','rb')); Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']; panel=np.load(N+'/panelgenes.npz')['panel']; Qp=Q.reindex(panel); fam=Qp.family.values; gen=Qp.genus.values
tax=pd.Series(fam).value_counts(); rg=np.random.default_rng(1)
def tab(x,gi):
    d=pd.DataFrame(dict(e=x[3]>0,sh=x[3],gen=gen[gi],f=fam[gi])); d['n']=d.f.map(tax)-1; d=d[d.n>=5]; d['sh']=d.sh/d.n; return d
r,c=tab(D['r'],D['g_r']),tab(D['b'],D['g_b'])
for lab,d in (('family',r),('control',c)):
    g=d.groupby('gen').e.agg(['sum','count']).values.astype(float); bs=[(lambda s:s[0]/s[1])(g[rg.integers(0,len(g),len(g))].sum(0)) for _ in range(2000)]; print(lab,len(d),d.gen.nunique(),d.e.mean().round(4),np.percentile(bs,[2.5,97.5]).round(3),'share median',d.sh.median().round(3))
# same strand both sides from panel
print('Mesorhizobium'); 


# ---- Share of arrays beside the gene

import os,numpy as np,pandas as pd,pickle,re,collections
N=STR_WORK+'/.cache/ncbi'; z=np.load(N+'/panelgenes.npz'); pl=z['pl']; GT=z['GT']; HT=z['HT']; panel=z['panel']
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q'].reindex(panel); print([c for c in Q.columns if re.search('gc|^bp|arr',c)][:20])
cols=['gi','ri','st','ln','k','cp','c','where','fam','gs','ge','gstr','ufam','ustr','udist','dfam','dstr','ddist','base']; ix={c:i for i,c in enumerate(cols)}
H=HT[(HT[:,ix['k']]>=5)&(HT[:,ix['cp']]>=4)]; print('arrays',len(H),'where',collections.Counter(H[:,ix['where']]))
wv=H[:,ix['where']]; 
near=((H[:,ix['ufam']]==1978)&(abs(H[:,ix['udist']])<=300))|((H[:,ix['dfam']]==1978)&(abs(H[:,ix['ddist']])<=300)); print('within 300 bp of family gene',near.sum(),collections.Counter(wv[near]))
n=np.bincount(GT[GT[:,5]==1978,0],minlength=len(panel))
tot=np.bincount(H[:,0],minlength=len(panel)); ns=np.bincount(H[near,0],minlength=len(panel)); has=n>0
print('genomes with family',has.sum(),'arrays there',tot[has].sum(),'near',ns[has].sum(),'share',ns[has].sum()/tot[has].sum())
ig=[v for v in np.unique(wv)]; 
for v in ig: m=wv==v; print('where',v,m.sum(),'near share in family genomes',near[m].sum()/max(1,has[H[m,0]].sum()))
# association: poisson-like OLS of log1p with size, GC, order fixed effect
import numpy.linalg as la
gc=pd.to_numeric(Q.get('gc',Q.get('gc_percent')),errors='coerce').values.astype(float); bp=pd.to_numeric(Q.bp,errors='coerce').values.astype(float); o=pd.factorize(Q.genus)[0]
ok=np.isfinite(gc)&np.isfinite(bp)&(o>=0)
def fit(y):
    d=pd.DataFrame(dict(y=np.log(y+.5),h=has.astype(float),l=np.log(bp),g=gc,g2=(gc-50)**2,o=o))[ok]; v=['y','h','l','g','g2']; w=d[v]-d.groupby('o')[v].transform('mean'); X=w[v[1:]].values; Y=w.y.values; b=la.lstsq(X,Y,rcond=None)[0]; r=Y-X@b
    A=la.inv(X.T@X); M=np.zeros((4,4)); 
    for _,i in pd.Series(range(len(d))).groupby(d.o.values): s=X[i.values].T@r[i.values]; M+=np.outer(s,s)
    se=np.sqrt((A@M@A)[0,0]); return np.exp([b[0],b[0]-1.96*se,b[0]+1.96*se]).round(3)
print('within genus ratio, all arrays',fit(tot),'without arrays <=300 bp of the gene',fit(tot-ns))


# ---- Conservation and charge

import os,glob,pickle,subprocess,collections,numpy as np,re
from Bio.Seq import Seq
from Bio.PDB import MMCIFParser,PDBParser,NeighborSearch
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T1
from Bio.SeqUtils.ProtParam import ProteinAnalysis as PA
FH=STR_WORK+'/.cache/ncbi/fhb'; P=FH+'/pdb'; TMP=FH+'/msa'; os.makedirs(TMP,exist_ok=True)
fam={};ctl=[]
for f in glob.glob(FH+'/loci/*.pkl'):
    d=pickle.load(open(f,'rb'))
    for x in d['out']:
        c=x['cds']
        if c[7]: continue
        s=x['seq'][x['off']:x['off']+x['glen']]; s=s if c[3]=='+' else str(Seq(s).reverse_complement())
        if len(s)%3: continue
        p=str(Seq(s).translate(table=11)).rstrip('*')
        if '*' in p or 'X' in p: continue
        p='M'+p[1:]
        if x['kind']=='fam' and 90<=len(p)<=160: fam[c[5]]=p
        elif x['kind']=='ctl': ctl.append(p)
pi=lambda L:np.array([PA(p).isoelectric_point() for p in L]); rg=np.random.default_rng(0)
fs=list(fam.values()); a=pi([fs[i] for i in rg.choice(len(fs),min(3000,len(fs)),False)]); b=pi([ctl[i] for i in rg.choice(len(ctl),3000,False)])
print('family proteins',len(fs),'pI median',np.median(a).round(2),np.percentile(a,[25,75]).round(2),'>8:',(a>8).mean().round(3),'| controls',np.median(b).round(2),'>8:',(b>8).mean().round(3))
open(TMP+'/all.fa','w').write(''.join(f'>{k}\n{v}\n' for k,v in fam.items()))
subprocess.run(f'cd {TMP} && rm -rf t && mmseqs easy-cluster all.fa c50 t --min-seq-id 0.5 -c 0.8 -v 1',shell=True,check=True)
reps=open(TMP+'/c50_rep_seq.fasta').read(); print('clusters at 50% identity',reps.count('>'))
def chain(f,ch): 
    s=PDBParser(QUIET=True).get_structure('x',f)[0][ch]; return ''.join(T1.get(r.resname,'X') for r in s)
g=chain(P+'/2gsc_mono.pdb','A'); r=chain(P+'/2rld_mono.pdb','A'); av=chain(P+'/8ub7_mono.pdb','B')
for q,sq in (('2gsc',g),('2rld',r),('Avd',av)): print(q,'pI',round(PA(sq.replace('X','')).isoelectric_point(),2),'net',sum(sq.count(x) for x in 'KR')-sum(sq.count(x) for x in 'DE'))
open(TMP+'/in.fa','w').write(reps+f'>PDB2gsc\n{g}\n>PDB2rld\n{r}\n')
subprocess.run(f'cd {TMP} && mafft --auto --thread 2 --quiet in.fa > out.fa',shell=True,check=True)
M={}
for rec in open(TMP+'/out.fa').read().split('>')[1:]:
    h,q=rec.split('\n',1); M[h.split()[0]]=q.replace('\n','').upper()
A=np.array([list(v) for k,v in M.items() if not k.startswith('PDB')]); AA='ACDEFGHIKLMNPQRSTVWY'; bgf=collections.Counter(''.join(fs)); tt=sum(bgf[x] for x in AA); q0=np.array([bgf[x]/tt for x in AA])
cons=[]
for j in range(A.shape[1]):
    c=np.array([(A[:,j]==x).sum() for x in AA],float); n=c.sum(); f=(c+q0*2)/(n+2); cons.append(((f*np.log2(f/q0)).sum(),n/len(A),AA[c.argmax()],c.max()/max(n,1),(c[AA.index('K')]+c[AA.index('R')])/max(n,1)))
# pentamer: burial and distance to Avd RNA after superposition
def usmat(x,y):
    subprocess.run(['USalign',x,y,'-mm','1','-ter','0','-m',TMP+'/m.txt'],capture_output=True); m=[l.split() for l in open(TMP+'/m.txt').read().split('\n')[2:5]]; m=np.array([[float(v) for v in l[1:]] for l in m]); return m[:,0],m[:,1:]
R=MMCIFParser(QUIET=True).get_structure('r',P+'/8ub7.cif')[0]
rna=np.array([x.coord for c in R if c.id in 'GHI' for q in c for x in q]); rt=np.array([x.coord for q in R['A'] if 'CA' in q for x in q])
res={}
for nm,key in (('2gsc','PDB2gsc'),('2rld','PDB2rld')):
    s=PDBParser(QUIET=True).get_structure(nm,f'{P}/{nm}_pent.pdb')[0]; sr=ShrakeRupley(); sr.compute(s,'R'); pent={(c.id,q.id[1]):q.sasa for c in s for q in c}
    mono={}
    for c in list(s): sr.compute(c,'R'); mono.update({(c.id,q.id[1]):q.sasa for q in c})
    t,rot=usmat(f'{P}/{nm}_pent.pdb',P+'/8ub7_pent.pdb')
    near={}
    for c in s:
        for q in c:
            X=np.array([x.coord for x in q])@rot.T+t; near.setdefault(q.id[1],[]).append((np.sqrt(((X[:,None]-rna[None])**2).sum(-1)).min(),np.sqrt(((X[:,None]-rt[None])**2).sum(-1)).min()))
    ch=[q for q in s['A']]; al=M[key]; cols=[j for j,x in enumerate(al) if x!='-']; print('##',nm,len(ch),len(cols))
    rows=[]
    for q,j in zip(ch,cols):
        n=q.id[1]; sm=np.mean([v for (c,k),v in mono.items() if k==n]); sp=np.mean([v for (c,k),v in pent.items() if k==n]); d=np.array(near[n]); rows.append((n,T1.get(q.resname,'X'),*[round(float(v),2) if not isinstance(v,str) else v for v in cons[j]],round(sm),round(sp),round(d[:,0].min(),1),round(d[:,1].min(),1)))
    res[nm]=rows
    top=sorted([w for w in rows if w[3]>.7],key=lambda w:-w[2])[:24]
    for w in sorted(top): print(w)
pickle.dump(dict(res=res,cons=cons,M=M,pI_f=a,pI_c=b),open(FH+'/cons.pkl','wb'))
print('cons sequence',''.join(c[2] if c[3]>.5 else c[2].lower() for c in cons if c[1]>.6))

