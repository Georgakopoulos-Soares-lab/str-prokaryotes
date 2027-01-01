# Cuts the empty version of every site (1 kb on both sides of the join) from an assembly without the insertion
import sys,os,gzip,pickle,collections,glob
from multiprocessing import Pool
W=sys.argv[1]; rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def mk(f):
    d=pickle.load(open(f,'rb')); need=collections.defaultdict(list)
    for i,s in enumerate(d['sites']):
        e=[(g['ds'],a,g) for a,g in s['geno'].items() if g['state']=='empty']; got=[]
        for ds,n in collections.Counter(x[0] for x in e).most_common():
            if any(abs(ds-y)<=5 for y in got) or len(got)==3: continue
            got.append(ds); a,g=next((a,g) for q,a,g in e if q==ds); need[a].append((i,ds,g,s))
    if not need: return 0
    out={}
    for a,v in need.items():
        S={x.split('\n',1)[0]:x.split('\n',1)[1].strip() for x in gzip.open(f'{W}/asm/{a}.fa.gz','rt').read().split('>')[1:]}
        for i,ds,g,s in v:
            q=S[g['ctg']]; gl=s['copy']['ge']-s['copy']['gs']; b=g['pos']
            if g['strand']=='-': b=len(q)-g['pos']-gl; q=rc(q)
            se=b-s['copy']['gs']+g['qe1']; l=max(0,se-1000); w=q[l:se+max(ds,0)+1000]; j=se-l
            out.setdefault(i,[]).append(dict(acc=a,ds=ds,win=w,j0=j+min(ds,0),j1=j+max(ds,0)))
    pickle.dump(out,open(f[:-3]+'.empty','wb')); return len(out)
if __name__=='__main__':
    with Pool(4) as p: r=p.map(mk,sorted(glob.glob(W+'/catalogue/*.pk')))
    print(sum(x>0 for x in r),sum(r))
