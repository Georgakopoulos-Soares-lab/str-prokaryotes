# copies that keep both ends of an element but not its gene: both end sequences of every element with paired arms are searched in the genome that holds it
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,sys,re,gzip,subprocess,shutil,numpy as np,pandas as pd
from multiprocessing import Pool
W=STR_WORK+'/mobility'; rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def fna(a):
    S={}
    for r in gzip.open(f'{W}/fna/{a}.fna.gz','rt').read().split('>')[1:]: h,q=r.split('\n',1); S[h.split()[0]]=re.sub('[^ACGT]','N',q.replace('\n','').upper())
    return S
def orf(s):
    m=0
    for t in (s,rc(s)):
        for k in range(3):
            c=[t[i:i+3] for i in range(k,len(t)-2,3)]; st=None
            for i,x in enumerate(c+['TAA']):
                if x in ('TAA','TAG','TGA'): 
                    if st is not None: m=max(m,3*(i-st))
                    st=None
                elif st is None and x in ('ATG','GTG','TTG'): st=i
    return m
def one(x):
    asm,d=x; T=f'{W}/tmp/nc_{asm}'; os.makedirs(T,exist_ok=True); out=[]
    try:
        S=fna(asm); open(T+'/g.fa','w').writelines(f'>{k}\n{v}\n' for k,v in S.items())
        with open(T+'/q.fa','w') as f:
            for r in d.itertuples(): f.write(f'>{r.Index}|L\n{r.seq[r.es:r.es+80]}\n>{r.Index}|R\n{r.seq[r.ee-80:r.ee]}\n')
        subprocess.run(f'cd {T}; makeblastdb -in g.fa -dbtype nucl -out g >/dev/null; blastn -task blastn -word_size 11 -query q.fa -db g -evalue 1e-4 -perc_identity 75 -dust no -max_target_seqs 5000 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore" -out o.tsv',shell=True,stderr=subprocess.DEVNULL)
        if os.path.getsize(T+'/o.tsv')==0: return out
        o=pd.read_csv(T+'/o.tsv',sep='\t',header=None,names='q s id len qs qe ss se ev bit'.split()); o['i']=o.q.str[:-2].astype(int); o['side']=o.q.str[-1]; o=o[o.len>=45]
        for (i,s),h in o.groupby(['i','s']):
            L=h[h.side=='L']; R=h[h.side=='R']; r=d.loc[i]; span=r.ee-r.es
            if len(L)==0 or len(R)==0: continue
            for l in L.itertuples():
                p=l.se>l.ss
                a0=l.ss-(l.qs-1) if p else l.ss+(l.qs-1)
                for q in R.itertuples():
                    if (q.se>q.ss)!=p: continue
                    b0=q.se+(80-q.qe) if p else q.se-(80-q.qe); n=(b0-a0+1) if p else (a0-b0+1)
                    if not 80<=n<=span+200: continue
                    lo,hi=min(a0,b0)-1,max(a0,b0); e=S[s][max(0,lo):hi]; e=e if p else rc(e)
                    out.append(dict(asm=asm,i=i,fam=r.fam2,ctg=s,lo=lo,hi=hi,p=p,n=n,span=span,lid=l.id,rid=q.id,orf=orf(e),seq=e))
    finally: shutil.rmtree(T,ignore_errors=True)
    return out
if __name__=='__main__':
    LX=pd.read_pickle(W+'/LX.pkl'); LX=LX[LX.fam2.isin(['TIGR02436','GxxExxY','DUF559'])&LX.hp&LX.intact&(LX.ee-LX.es).between(250,900)]; LX=LX[LX.pairs>=16]
    J=[(k,d[['seq','es','ee','fam2']]) for k,d in LX.groupby('asm') if os.path.exists(f'{W}/fna/{k}.fna.gz')]; out=[]
    if len(sys.argv)>2: J=J[:int(sys.argv[2])]
    del LX
    with Pool(int(sys.argv[1])) as p:
        for r in p.imap_unordered(one,J,chunksize=4): out+=r
    O=pd.DataFrame(out); O.to_pickle(W+'/noncds.pkl'); print(len(J),len(O)); 
