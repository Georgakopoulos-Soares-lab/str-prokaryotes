import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import gzip,glob,collections,re,numpy as np,pandas as pd,pickle,os,sys,subprocess,time,ctypes,itertools
from Bio.Seq import Seq
W=STR_WORK+'/mobility/mob/'
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
sh=lambda c:subprocess.run(c,shell=True,capture_output=True,text=True)
def fna(p):
    d={}
    for x in gzip.open(p,'rt').read().split('>')[1:]:
        h,s=x.split('\n',1); d[h.split()[0]]=s.replace('\n','').upper()
    return d
def hits(q,p,mm):
    x=np.frombuffer(q.encode(),np.uint8); n=len(q)-len(p)+1; s=np.zeros(max(n,0),np.int16)
    for i,c in enumerate(p.encode()): s+=x[i:n+i]!=c
    return np.flatnonzero(s<=mm)
def longorf(s):
    b=('',0,0)
    for st,q in ((1,s),(-1,rc(s))):
        for f in range(3):
            t=q[f:]; t=t[:len(t)//3*3]; pos=0
            for p in str(Seq(t).translate(table=11)).split('*'):
                k=re.search('[MVL]',p)
                if k and len(p)-k.start()>len(b[0]):
                    a=f+3*(pos+k.start()); e=f+3*(pos+len(p)); b=('M'+p[k.start()+1:],st,(a,e) if st==1 else (len(s)-e,len(s)-a))
                pos+=len(p)+1
    return b
def endscore(p,q,k=16):
    w=np.linspace(1.4,.6,k); best=-9
    for d in (0,1,-1):
        P,Q=(p[1:],q) if d==1 else (p,q[1:]) if d==-1 else (p,q)
        n=min(k,len(P),len(Q)); m=sum(w[i]*(1 if P[i]==Q[i] else -.6) for i in range(n))-(1 if d else 0); best=max(best,m)
    return best
IS={}
for x in open(W+'isf/IS.fna').read().split('>')[1:]:
    h,s=x.split('\n',1); IS[h.split()[0]]=s.replace('\n','').upper()
IC=pd.read_csv(W+'isf/IS.csv').drop_duplicates('Name').set_index('Name')
def scan(a,b,top=8):
    res=sorted(((max(endscore(a,s[:20])+endscore(b,rc(s[-20:])),endscore(a,rc(s[-20:]))+endscore(b,s[:20])),n) for n,s in IS.items()),reverse=True)
    return [(round(x,1),n,IS[n][:20],rc(IS[n][-20:]),IC.DR.get(n.split('_')[0]),IC.Origin.get(n.split('_')[0])) for x,n in res[:top]]
def tsdlen(s,x,y,lo=4,hi=13): return max((n for n in range(lo,hi+1) if x>=n and s[x-n:x]==s[y:y+n]),default=0)
def genesof(acc):
    z=np.load(STR_WORK+'/mobility/work/.cache/ncbi/genes.npz',allow_pickle=True); return z
