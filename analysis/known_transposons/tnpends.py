import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import gzip,re,numpy as np,collections
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def fna(p):
    d={}
    for x in gzip.open(p,'rt').read().split('>')[1:]:
        h,s=x.split('\n',1); d[h.split()[0]]=s.replace('\n','').upper()
    return d
def ends(L,R,mt=8,kt=5):
    """L: sequence to the left of (and into) the gene, R: from inside the gene to the right. All (x,y): exact direct repeat of kt..13 bp outside, terminal inverted repeat with at least mt of 14 matches"""
    ix=collections.defaultdict(list)
    for y in range(14,len(R)-kt+1): ix[R[y:y+kt]].append(y)
    o=[]
    for x in range(kt,len(L)-14):
        w=L[x:x+14]
        for y in ix.get(L[x-kt:x],()):   # repeat of exactly kt read outwards on the left is L[x-kt:x]; longer repeats handled below
            pass
        for n in range(13,kt-1,-1):
            if x<n: continue
            t=L[x-n:x]
            for y in ix.get(t[:kt],()):
                if R[y:y+n]==t:
                    e=rc(R[y-14:y]); m=sum(a==b for a,b in zip(w,e))
                    if m>=mt: o.append((x,y,n,m,w,e))
    b={}
    for t in o:
        if (t[0],t[1]) not in b or b[(t[0],t[1])][2]<t[2]: b[(t[0],t[1])]=t
    return list(b.values())
def job(a):
    acc,genes=a   # genes: replicon index,start,end,strand,product
    g=list(fna(f'{STR_WORK}/mobility/fna/{acc}.fna.gz').values()); out=[]
    for k,s,e,st,p in genes:
        if k>=len(g): continue
        q=g[k]; L=q[max(0,s-500):s+20]; R=q[e-20:e+500]
        for x,y,n,m,w,v in ends(L,R,9,4):
            out.append((acc,k,s,e,p,max(0,s-500)+x,e-20+y,n,m,w,v))
    return out
