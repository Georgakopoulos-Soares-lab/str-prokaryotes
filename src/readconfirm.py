# confirms the length of one repeat in raw Illumina reads, one isolate per independent origin
# usage: python readconfirm.py jobs.pkl out.pkl   jobs: list of (locus, origin, assembly, length, [biosamples in order of preference], left flank, unit, right flank)
import sys,re,pickle,zlib,time,urllib.request,collections,os
from multiprocessing import Pool
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
def get(u,h={},n=None):
    r=urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=30); return r if n is None else r.read(n)
def one(j):
    loc,o,cand,L,l,u,r=j; core=[(l.encode(),u.encode(),r.encode()),(rc(r).encode(),rc(u).encode(),rc(l).encode())]; t0=time.time()
    for acc,bs in cand:
        rr=[]
        for k in range(4):
            try: rr=[x.split('\t') for x in get(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bs}&result=read_run&fields=run_accession,instrument_platform,fastq_ftp&format=tsv').read().decode().strip().split('\n')[1:]]; break
            except Exception: time.sleep(1+2*k)
        rr=[x for x in rr if x[1]=='ILLUMINA' and 'ftp.' in x[2]]
        if not rr: continue
        c=collections.Counter(); got=0; tail=b''; z=zlib.decompressobj(31); h=None; bad=0; url='https://'+rr[0][2].split(';')[-1]
        while got<90<<20 and time.time()-t0<150 and sum(c.values())<20:
            try:
                if h is None: h=get(url,{'Range':f'bytes={got}-'})
                d=h.read(1<<20)
            except Exception:
                h=None; bad+=1; time.sleep(bad)
                if bad>4: break
                continue
            if not d: break
            got+=len(d); q=z.decompress(d)
            while z.eof and z.unused_data: x=z.unused_data; z=zlib.decompressobj(31); q+=z.decompress(x)
            t=tail+q; k=t.rfind(b'\n')+1; tail=t[k:]; t=t[:k]
            for a,m,b in core:
                i=t.find(a)
                while i>=0:
                    e=i+len(a); n=0
                    while t[e:e+1]==m: e+=1; n+=1
                    if t[e:e+len(b)]==b: c[n]+=1
                    i=t.find(a,i+1)
        if sum(c.values())>=5: return loc,o,acc,L,dict(c),rr[0][0]
    return loc,o,cand[0][0],L,None,None
if __name__=='__main__':
    J=pickle.load(open(sys.argv[1],'rb')); out=[]
    with Pool(10) as p:
        for x in p.imap_unordered(one,J): out.append(x); pickle.dump(out,open(sys.argv[2],'wb')); print(x,flush=True)
    print('DONE')
