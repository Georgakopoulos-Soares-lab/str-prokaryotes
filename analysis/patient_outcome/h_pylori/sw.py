import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import gzip,re,mappy,pandas as pd,numpy as np,pickle,os
from concurrent.futures import ProcessPoolExecutor
S=''.join(l.strip() for l in gzip.open('GCF_000008525.1_ASM852v1_genomic.fna.gz','rt') if l[0]!='>'); rc=mappy.revcomp
G={}
for l in gzip.open('GCF_000008525.1_ASM852v1_genomic.gff.gz','rt'):
    f=l.rstrip('\n').split('\t')
    if len(f)<9: continue
    a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
    if f[2] in('gene','pseudogene'): G[a.get('old_locus_tag',a['locus_tag']).split('%2C')[0]]=dict(name=a.get('gene',''),s=int(f[3])-1,e=int(f[4]),st=f[6],prod='')
    elif f[2]=='CDS':
        for g in G.values():
            if g['s']<=int(f[3])-1 and g['e']>=int(f[4]): g['prod']=a.get('product','')
RX=re.compile(r'G{7,}|C{7,}|A{9,}|T{9,}|'+'|'.join(r'(?P<u%d>[ACGT]{%d})(?P=u%d){%d,}'%(u,u,u,c) for u,c in((2,4),(4,2),(5,2),(7,2),(8,2))))
U=100; Q={}
for k,g in G.items():
    q=S[max(0,g['s']-U-20):g['e']+U+20]; q=q if g['st']=='+' else rc(q); L=g['e']-g['s']; r=[]
    for m in RX.finditer(q):
        x=m.group(); p=m.start()-U-20
        if len(set(x))==1 and len(x)<7: continue
        if -60<p<L*.9: r.append((p,x))
    if r and L>200 and len(q)==L+2*U+40: Q[k]=(q,L,r)
COD={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate('TCAG') for j,b in enumerate('TCAG') for k,c in enumerate('TCAG')}
def one(acc):
    C=[]
    for l in open(f'g/{acc}.fna'):
        if l[0]=='>': C.append([])
        else: C[-1].append(l.strip().upper())
    fa=f'{STR_WORK}/outcome/tmp/{acc}.fa'; C=[''.join(c) for c in C]; open(fa,'w').write(''.join(f'>{i}\n{c}\n' for i,c in enumerate(C))); al=mappy.Aligner(fa,preset='asm20',best_n=5); os.remove(fa); o={}
    for k,(q,L,r) in Q.items():
        H=[h for h in al.map(q) if h.q_en-h.q_st>.5*len(q)]
        if not H: continue
        h=max(H,key=lambda h:h.mlen); c=C[int(h.ctg)]; A,B=max(0,h.r_st-400),min(len(c),h.r_en+2500); 
        # position in the target of the reference start codon
        tgt=c[h.r_st:h.r_en]; tq=h.q_st if h.strand>0 else len(q)-h.q_en; cg=h.cigar if h.strand>0 else h.cigar[::-1]; t=0; pos=None; mp={}; want=[U+20]+[U+20+p for p,_ in r]
        x=tq
        for n,op in cg:
            if op in(0,7,8):
                for w in want:
                    if x<=w<x+n: mp[w]=t+w-x
                x+=n;t+=n
            elif op==1:
                for w in want:
                    if x<=w<x+n: mp[w]=t
                x+=n
            elif op in(2,3): t+=n
        if h.strand>0: full=c[h.r_st:B]
        else: full=rc(c[max(0,h.r_st-2500):h.r_en])
        if U+20 not in mp: continue
        s=mp[U+20]; st=full[s:s+3]; aa=0; edge=True
        for i in range(s,len(full)-2,3):
            if COD.get(full[i:i+3],'X')=='*': edge=False; break
            aa+=1
        T=[]
        for (p,xx) in r:
            w=mp.get(U+20+p); n=-1
            if w is not None:
                u=next((v for v in range(1,10) if xx==xx[:v]*(len(xx)//v)),None) if len(set(xx))>1 else 1
                u=u or 1; un=xx[:u]; z=full[max(0,w-12):w+len(xx)+25]; b=0
                for a in range(len(z)):
                    n_=0
                    while z[a+n_*u:a+(n_+1)*u]==un: n_+=1
                    b=max(b,n_)
                n=b
            T.append(n)
        o[k]=(aa if not edge else -1,st,h.mlen/h.blen,T)
    return acc,o
if __name__=='__main__':
    print(len(Q),'genes with repeats'); print(Q.get('HP0638',('',0,0))[1:],G.get('HP0638')); A=pd.read_csv('coh.csv').acc.tolist()
    with ProcessPoolExecutor(3) as ex: O=dict(ex.map(one,A,chunksize=8))
    pickle.dump((O,{k:(v[1],v[2],G[k]['name'],G[k]['prod']) for k,v in Q.items()}),open('O.pkl','wb')); print('DONE',len(O))
