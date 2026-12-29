# compares both C counters with a plain regular-expression count on random sequence; needs no data
import os,sys,re,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','src')); import scanlib
rng=np.random.default_rng(0); s=''.join(rng.choice(list('ACGT'),300000,p=[.35,.15,.15,.35])); L=list(s)
for u,c,p in (('ACGTACC',6,5000),('AT',9,20000),('G',12,40000),('AAGC',7,60000)): L[p:p+len(u)*c]=list(u*c)
s=''.join(L); prim=lambda u:not any(len(u)%j==0 and u==u[:j]*(len(u)//j) for j in range(1,len(u)))
def count(k):  # maximal runs with at least 3 copies and 10 bp
    n=0;i=0
    while i+k<len(s):
        if s[i]==s[i+k]:
            j=i
            while j+k<len(s) and s[j]==s[j+k]: j+=1
            l=j-i+k
            if l>=3*k and l>=10 and prim(s[i:i+k]): n+=1
            i=j
        i+=1
    return n
want=[count(k) for k in range(1,10)]; R,h,H=scanlib.scan(('>x\n'+s+'\n').encode(),sim=0); got=[int(x) for x in R['n'][0][1:]]; assert got==want,(got,want); print('finished-genome counter agrees',got)
try: import agglib
except OSError as e: print('draft counter not compiled here:',e); sys.exit()
A=agglib.scan(('>x\n'+s+'\n').encode(),mode=0)[0]; got=[int(x) for x in A['n'][0][1:]]; assert got==want,(got,want); print('draft counter agrees')
