import re,glob,pickle,mappy,collections; rc=mappy.revcomp
COD={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate('TCAG') for j,b in enumerate('TCAG') for k,c in enumerate('TCAG')}
RX=re.compile(r'G{7,}|C{7,}|A{9,}|T{9,}|'+'|'.join(r'(?P<u%d>[ACGT]{%d})(?P=u%d){%d,}'%(u,u,u,c) for u,c in((2,5),(4,3),(5,3),(7,2),(8,2))))
T=[];ML={}
for a in('GCF_000008805.1','GCF_000009105.1','GCF_000009465.1'):
    S={};
    for l in open(glob.glob(f'{a}/ncbi_dataset/data/*/*.fna')[0]):
        if l[0]=='>': n=l[1:].split()[0]; S[n]=[]
        else: S[n].append(l.strip().upper())
    S={n:''.join(x) for n,x in S.items()}; P={};G=[]
    for l in open(glob.glob(f'{a}/ncbi_dataset/data/*/genomic.gff')[0]):
        f=l.rstrip('\n').split('\t')
        if len(f)<9: continue
        t=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
        if f[2] in('gene','pseudogene') and t.get('gene_biotype') in('protein_coding','pseudogene'): G.append((f[0],int(f[3])-1,int(f[4]),f[6],t.get('old_locus_tag',t['locus_tag']).split('%2C')[0],t.get('gene',''),t['ID']))
        elif f[2]=='CDS': P[t.get('Parent')]=t.get('product','')
    for c,s,e,st,k,g,i in G:
        L=e-s; ext=900; A,B=max(0,s-60),e+ext
        q=S[c][A:B] if st=='+' else rc(S[c][max(0,s-ext):e+60]); o=60
        if a=='GCF_000008805.1' and g in('adk','aroE','fumC','gdhA','pgm','abcZ','pdhA','aceF','glnA','recA') : ML[g]=q[o+60:o+510]
        for m in RX.finditer(q[:o+L+30]):
            x=m.group();p=m.start()-o
            if p<3 or (len(set(x))>1 and len(set(x))==0): continue
            if p>1500: continue
            u=len(x) if len(set(x))==1 else next(j for j in range(2,9) if x[:j]*(len(x)//j)==x[:len(x)//j*j])
            if len(set(x))>1 and u%3==0: continue
            b=q[o+p+len(x)+6:o+p+len(x)+6+600]
            if len(b)<200: continue
            T.append(dict(ref=a,k=k,gene=g,prod=P.get(i,''),L=L,p=p,tract=x[:30],body=b,up=q[max(0,o+p-120):o+p],start=q[o:o+3]))
# same gene from more than one reference: keep one body per gene family and tract place
K=[]
for t in T:
    al=mappy.Aligner(seq=t['body'],preset='asm20',k=11,w=4); dup=False
    for q in K:
        h=max(al.map(q['body']),key=lambda h:h.mlen,default=None)
        if h and h.mlen>.6*min(len(q['body']),len(t['body'])) and abs(h.q_st-h.r_st)<40: q['also'].append(t['k']);dup=True;break
    if not dup: t['also']=[];K.append(t)
pickle.dump((K,ML),open('nmref.pkl','wb')); print(len(T),len(K),list(ML))
if __name__=='__main__':
    for t in K: print(t['k'],t['gene'],t['prod'][:60],t['L'],t['p'],t['tract'],t['also'][:3])
