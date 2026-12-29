
import os,re,gzip,time,pickle,random,urllib.request,ctypes,itertools,io
HB=os.path.dirname(os.path.abspath(__file__))
from pyhmmer import easel,plan7,hmmer
ab=easel.Alphabet.amino()
def lh(f):
    with plan7.HMMFile(f) as h: return h.read()
H1=lh(HB+'/TIGR02436.1.hmm'); H2=lh(HB+'/NF033474.1.hmm')
MK=['TIGR01164.1','TIGR01067.1','TIGR01009.1','TIGR01021.1','TIGR01049.1','TIGR01050.1','TIGR00060.1','TIGR01071.1','TIGR03632.1','TIGR01079.1']
HM=[lh(f'{HB}/{m}.hmm') for m in MK if os.path.exists(f'{HB}/{m}.hmm')]
L=ctypes.CDLL(HB+'/arr.so')
def arrays(s):
    o=(ctypes.c_int*(3*20000))(); c=L.arrays(s.encode(),len(s),o,20000); return [(o[3*i],o[3*i+1],o[3*i+2]) for i in range(c)]
cmp=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(cmp)[::-1]
B='TCAG'; T=dict(zip([a+b+c for a in B for b in B for c in B],'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def tr(s): return ''.join([T.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)]).rstrip('*').replace('*','X')
def scan(ps,hs):
    q=easel.DigitalSequenceBlock(ab,[easel.TextSequence(name=str(i).encode(),sequence=p).digitize(ab) for i,p in enumerate(ps)]); out=[]
    for h in hmmer.hmmsearch(hs,q,cpus=1,bit_cutoffs='gathering'): out.append({int(x.name):x.score for x in h if x.included})
    return out
def dl(u,n=9):
    u=u.replace('ftp://','https://')
    for a in range(n):
        try: return urllib.request.urlopen(u,timeout=60).read()
        except Exception as e: er=e; time.sleep(1+2*a+random.random())
    raise er
FL=700
def loci(cds,S,fam,avd,nctl=2,seed=1):
    out=[]; rnd=random.Random(seed); n=len(cds); fs=set(fam)|set(avd)
    ctl=[i for i in range(1,n-1) if 300<=cds[i][2]-cds[i][1]+1<=420 and i not in fs and cds[i-1][0]==cds[i][0]==cds[i+1][0] and cds[i-1][3]==cds[i][3]==cds[i+1][3] and 'ranspos' not in cds[i][4]]
    ctl=rnd.sample(ctl,min(len(ctl),nctl*len(fam)))
    for kind,ii in (('fam',fam),('ctl',ctl)):
        for i in ii:
            c=cds[i]; q=S[c[0]]; a=c[1]-1; e=c[2]; nb=[cds[j] if 0<=j<n and cds[j][0]==c[0] else None for j in (i-1,i+1)]
            lo=max(0,a-FL); out.append(dict(kind=kind,cds=c,nb=nb,seq=q[lo:e+FL],off=a-lo,glen=e-a,clen=len(q)))
    return out
def genome(x):
    g,u,f=x
    if os.path.exists(f): return 1
    try:
        t=gzip.decompress(dl(u)).decode(); i=t.index('##FASTA'); S={}
        for r in t[i+8:].split('>')[1:]:
            h,q=r.split('\n',1); S[h.split(None,1)[0]]=q.replace('\n','').upper()
        cds=[];rr=[]
        for l in t[:i].split('\n'):
            if '\tCDS\t' in l:
                w=l.split('\t'); p=re.search(r'product=([^;]*)',w[8]); d=re.search(r'ID=([^;]*)',w[8]); gn=re.search(r'(?:;|^)gene=([^;]*)',w[8]); cds.append((w[0],int(w[3]),int(w[4]),w[6],p.group(1) if p else '',d.group(1) if d else '',gn.group(1) if gn else ''))
            elif '\trRNA\t' in l: w=l.split('\t'); rr.append((w[0],int(w[3]),int(w[4]),w[6],w[8][:120]))
        cds.sort(key=lambda c:(c[0],c[1])); ix=[k for k,c in enumerate(cds) if 210<=c[2]-c[1]+1<=900]; ps=[]
        for k in ix: c=cds[k]; s=S[c[0]][c[1]-1:c[2]]; ps.append(tr(s if c[3]=='+' else rc(s)) or 'X')
        a,b=scan(ps,[H1,H2]); avd=[ix[k] for k in b]; fam=[ix[k] for k in a if k not in b]
        ar=[(n,)+z for n,s in S.items() for z in arrays(s)]; bp=sum(map(len,S.values())); gc=sum(s.count('G')+s.count('C') for s in S.values())
        pn={}; cn={}; tab=[(cn.setdefault(c[0],len(cn)),c[1],c[2],c[3]=='+',pn.setdefault(c[4],len(pn))) for c in cds]
        o=dict(g=g,out=loci(cds,S,fam,avd),nf=len(fam),na=len(avd),ncds=len(cds),bp=bp,gc=gc/max(bp,1),ncon=len(S),arr=ar,tab=tab,pn=list(pn),rr=rr,fid=[cds[k][5] for k in fam])
        with gzip.open(f+'.t','wb',3) as h: pickle.dump(o,h)
        os.rename(f+'.t',f); return 1
    except Exception as e: return repr(e)[:90]
def meta(x):
    import pyrodigal
    g,u,f,mx=x
    if os.path.exists(f): return 1
    try:
        t=gzip.decompress(dl('https://'+u)).decode(); S={}; n=0; tot=0; nc=0
        for r in t.split('>')[1:]:
            h,q=r.split('\n',1); q=q.replace('\n','').upper(); tot+=len(q); nc+=1
            if len(q)>=1500: S[h.split(None,1)[0]]=q
        ks=list(S); random.Random(3).shuffle(ks); use=[]
        for k in ks:
            if n>=mx: break
            use.append(k); n+=len(S[k])
        gf=pyrodigal.GeneFinder(meta=True,closed=False,min_gene=90); cds=[]; ps=[]
        for k in use:
            for j,p in enumerate(gf.find_genes(S[k].encode())): 
                cds.append((k,p.begin,p.end,'+' if p.strand>0 else '-','',f'{k}_{j}','')); ps.append((p.translate().rstrip('*').replace('*','X')) or 'X')
        r=scan(ps,[H1,H2]+HM); fam=[k for k in r[0] if k not in r[1]]
        o=dict(g=g,out=loci(cds,S,fam,list(r[1])),nf=len(fam),na=len(r[1]),mk=[len(z) for z in r[2:]],ncds=len(cds),bp=n,tot=tot,ncon=nc,fp=[ps[k] for k in fam])
        with gzip.open(f+'.t','wb',3) as h: pickle.dump(o,h)
        os.rename(f+'.t',f); return 1
    except Exception as e: return repr(e)[:90]
