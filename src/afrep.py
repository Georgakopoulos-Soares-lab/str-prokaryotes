# maps repeats in coding sequence to residues of predicted structures
import re,gzip,pickle,numpy as np,pandas as pd
B='TCAG'; CT={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN')); tr=lambda s:''.join(CT.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
def reads(f):
    o={}
    for r in open(f).read().split('>')[1:]: h,q=r.split('\n',1); o[h.split()[0]]=re.sub('[^ACGT]','N',q.replace('\n','').upper())
    return o
def orfs(S,K=20):
    D={}
    for c,s in S.items():
        n=len(s)
        for st,t in (('+',s),('-',rc(s))):
            for f in range(3):
                p=tr(t[f:]); i=0
                for m in re.finditer(r'[^*]+',p):
                    q=m.group()
                    if len(q)>=30: D.setdefault(q[-K:],[]).append((c,st,f+3*m.start(),f+3*m.end(),q))
    return D
def runs(s):  # repeats by the paper's gene-level thresholds: (start,end,unit length,class)
    out=[]; n=len(s)
    for k in range(1,10):
        i=0
        while i<n-k:
            j=i
            while j+k<n and s[j]==s[j+k]: j+=1
            L=j-i+k
            if L>=2*k and j>i:
                u=s[i:i+k]; ok=not any(k%d==0 and u==u[:d]*(k//d) for d in range(1,k)) and 'N' not in u
                if ok:
                    c=None; cp=L//k
                    if k==1: c='A/T tract' if u in 'AT' and L>=9 else 'G/C tract' if u in 'GC' and L>=8 else None
                    elif k==2 and cp>=5 or k==4 and cp>=3: c='2 or 4 bp unit'
                    elif k==3 and cp>=4: c='3 bp unit'
                    elif k in(5,7,8) and cp>=3: c='5, 7 or 8 bp unit'
                    elif k in(6,9) and cp>=3: c='6 or 9 bp unit'
                    if c: out.append((i,i+L,k,c,u))
                i=j+1 if j>i else i+1
            else: i=j+1
    return out
def proteome(af,fna,gff=None):
    P=pickle.load(open(af,'rb')); S=reads(fna); D=orfs(S); rows=[]; prot=[]; T={c:(s,rc(s)) for c,s in S.items()}
    for n,(q,pl,ca,nb) in P.items():
        acc=n.split('-')[1]; hit=None
        if len(q)<30: continue
        for h in D.get(q[-20:],[]):
            if h[4][-len(q)+1:]==q[1:] and len(h[4])>=len(q): hit=h; break
        if hit is None: prot.append((acc,len(q),None,None,None,None)); continue
        c,st,a,b,_=hit; a=b-3*len(q); t=T[c][st=='-'][a:b]; L=len(S[c]); lo,hi=(a,b) if st=='+' else (L-b,L-a); prot.append((acc,len(q),c,lo+1,hi+3 if st=='+' else hi,st))
        for i,j,k,cl,u in runs(t): 
            r0,r1=i//3,(j-1)//3; rows.append((acc,n,len(q),i,j,k,cl,u,r0,r1,float(pl[r0:r1+1].mean()),float(nb[r0:r1+1].mean()),float(pl.mean()),float((pl<70).mean()),float((pl<50).mean()),q[r0:r1+1]))
    return pd.DataFrame(prot,columns='acc len c lo hi st'.split()),pd.DataFrame(rows,columns='acc name len i j k cls unit r0 r1 pl nb plmean f70 f50 aa'.split()),P
