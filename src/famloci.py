# reads genomes from NCBI and keeps the surroundings of chosen gene families and of control genes
import os,sys,re,gzip,pickle,random,time,urllib.request,collections
from multiprocessing import Pool
N=sys.argv[1]; J=pickle.load(open(N+'/scr/jobs.pkl','rb')); FAM=J['fam']; OUT=N+'/scr/loci'; os.makedirs(OUT,exist_ok=True); FL=700
def dl(u):
    for a in range(6):
        try: return gzip.decompress(urllib.request.urlopen(u,timeout=90).read()).decode()
        except Exception as e: er=e; time.sleep(1.5+3*a)
    raise er
def one(x):
    asm,fp=x; f=f'{OUT}/{asm}.pkl'
    if os.path.exists(f): return 1
    try:
        l=f'{N}/fna/{asm}.fna.gz'; s=gzip.open(l,'rt').read() if os.path.exists(l) else dl(fp.replace('ftp://','https://').rstrip('/')+'/'+fp.rstrip('/').rsplit('/',1)[1]+'_genomic.fna.gz'); S={}
        for r in s.split('>')[1:]: h,q=r.split('\n',1); S[h.split(None,1)[0]]=q.replace('\n','').upper()
        cds=sorted([c for c in pickle.load(open(f'{N}/gp/{asm}.pk','rb'))[1]],key=lambda c:(c[0],c[1])); n=len(cds); out=[]; rnd=random.Random(1)
        fam=[i for i,c in enumerate(cds) if c[4] in FAM]; fs=set(fam)
        ctl=[i for i in range(1,n-1) if 300<=cds[i][2]-cds[i][1]+1<=420 and i not in fs and cds[i-1][0]==cds[i][0]==cds[i+1][0] and cds[i-1][3]==cds[i][3]==cds[i+1][3] and 'transpos' not in (cds[i][4] or '')]; ctl=rnd.sample(ctl,min(len(ctl),2*len(fam)))
        for kind,ii in (('fam',fam),('ctl',ctl)):
            for i in ii:
                c=cds[i]; q=S.get(c[0]); 
                if q is None: continue
                a=c[1]-1; e=c[2]; nb=[cds[j][:5] if 0<=j<n and cds[j][0]==c[0] else None for j in (i-1,i+1)]; lo=max(0,a-FL); out.append(dict(kind=kind,cds=c[:5]+(c[7],),nb=nb,seq=q[lo:e+FL],off=a-lo,glen=e-a))
        pickle.dump(dict(asm=asm,out=out),open(f+'.t','wb')); os.replace(f+'.t',f); return 1
    except Exception as e: return repr(e)[:90]
if __name__=='__main__':
    t0=time.time()
    with Pool(6) as p:
        for i,r in enumerate(p.imap_unordered(one,J['jobs'],chunksize=2)):
            if r!=1: print(r,flush=True)
            if i%200==0: print(i,len(J['jobs']),round(time.time()-t0),flush=True)
    print('DONE',flush=True)
