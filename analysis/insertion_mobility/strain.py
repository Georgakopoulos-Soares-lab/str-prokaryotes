# for each species: does another strain hold the site of a copy with the copy (filled) or without it (empty), and where exactly does the insertion begin and end
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,sys,re,gzip,pickle,ctypes,subprocess,shutil,collections,numpy as np,pandas as pd
from multiprocessing import Pool
W=STR_WORK+'/mobility'; _sw=ctypes.CDLL(W+'/s/sw.so')
def sw(a,b): o=(ctypes.c_int*6)(); s=_sw.sw(a.encode(),len(a),b.encode(),len(b),o); return (s,)+tuple(o)
rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def fna(a):
    S=[]
    for r in gzip.open(f'{W}/fna/{a}.fna.gz','rt').read().split('>')[1:]: h,q=r.split('\n',1); S.append((h.split()[0],re.sub('[^ACGT]','N',q.replace('\n','').upper())))
    return S
def one(x):
    sp,d,asms=x; T=f'{W}/tmp/{abs(hash(sp))}'; os.makedirs(T,exist_ok=True); seqs={}; out=[]
    try:
        with open(T+'/db.fa','w') as f:
            for a in asms:
                for n,s in fna(a): seqs[(a,n)]=s; f.write(f'>{a}|{n}\n{s}\n')
        with open(T+'/q.fa','w') as f:
            for r in d.itertuples(): f.write(f'>{r.Index}|L\n{r.seq[max(0,r.a-900):r.a]}\n>{r.Index}|R\n{r.seq[r.b:r.b+900]}\n')
        subprocess.run(f'cd {T}; makeblastdb -in db.fa -dbtype nucl -out db >/dev/null; blastn -task megablast -word_size 20 -query q.fa -db db -evalue 1e-20 -perc_identity 88 -max_target_seqs 500 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen" -out o.tsv',shell=True,stderr=subprocess.DEVNULL)
        if os.path.getsize(T+'/o.tsv')==0: return out
        o=pd.read_csv(T+'/o.tsv',sep='\t',header=None,names='q s id len qs qe ss se ev bit ql'.split()); o['i']=o.q.str.split('|').str[0].astype(int); o['side']=o.q.str[-1]; o=o[o.len>=100]
        R=dict(tuple(o[o.side=='R'].groupby(['i','s'])))
        for (i,s),lh in o[o.side=='L'].groupby(['i','s']):
            rh=R.get((i,s))
            if rh is None: continue
            r=d.loc[i]; asm,ctg=s.split('|',1); best=None
            for x_ in lh.itertuples():
                for y in rh.itertuples():
                    p=x_.se>x_.ss
                    if p!=(y.se>y.ss): continue
                    D=(y.ss-x_.se) if p else (x_.se-y.ss); exp=(x_.ql-x_.qe)+(r.b-r.a)+(y.qs-1)
                    if D<-200 or D>3000: continue
                    if best is None or x_.bit+y.bit>best[0]: best=(x_.bit+y.bit,x_,y,p,D,exp)
            if not best: continue
            _,x_,y,p,D,exp=best; S=seqs[(asm,ctg)]; lo,hi=max(0,min(x_.se,y.ss)-500),max(x_.se,y.ss)+500; E=S[lo:hi]; E=E if p else rc(E); rec=dict(i=i,sp=sp,strain=asm,D=D,exp=exp,E=E)
            if D>exp-150: rec['state']='filled' if D<exp+150 else 'longer'
            else:
                FL=r.seq[max(0,r.a-900):r.a]; FR=r.seq[r.b:r.b+900]; l=sw(FL,E); q=sw(FR,E); ov=l[4]-q[3]
                rec.update(state='empty',lid=l[5]/max(l[6],1),llen=l[6],rid=q[5]/max(q[6],1),rlen=q[6],ov=ov,left_keep=len(FL)-l[2],right_keep=q[1],eL=l[4],eR=q[3],over=E[q[3]:l[4]] if ov>0 else '')
            out.append(rec)
    finally: shutil.rmtree(T,ignore_errors=True)
    return out
if __name__=='__main__':
    LX=pd.read_pickle(W+'/LX.pkl'); LX=LX[LX.fam2.isin(['TIGR02436','GxxExxY','DUF559'])&(LX.b-LX.a<900)]; st=pd.read_csv(W+'/strains.csv'); st=st[[os.path.exists(f'{W}/fna/{a}.fna.gz') for a in st.assembly]]
    sp=pd.read_csv(gzip.open(W+'/z/STR_prokaryotes_data/7_Intermediate_files/csv/finished_genome_repeat_counts.csv.gz'),usecols=['index','spid']).set_index('index').spid
    LX['sp']=sp.reindex(LX.asm).values; g=st.groupby('species').assembly.apply(list); J=[(k,d,g[k]) for k,d in LX[LX.sp.isin(g.index)].groupby('sp')]
    J.sort(key=lambda j:-len(j[2])*len(j[1])); out=[]
    with Pool(int(sys.argv[1])) as p:
        for r in p.imap_unordered(one,J): out+=r
    O=pd.DataFrame(out); O.to_pickle(W+'/strain_sites.pkl'); print(len(J),len(O),O.state.value_counts().to_dict())
