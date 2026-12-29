# streams metagenome reads of the samples behind gut genomes and counts the distance between exact 15 bp flanks (hairpin arms and insertion junctions)
import sys,os,time,pickle,ctypes,zlib,urllib.request,numpy as np,pandas as pd
from multiprocessing import Pool
HB=sys.argv[1]; SO=sys.argv[2]; CAP=float(sys.argv[3])*1e6; O=HB+'/r'; os.makedirs(O,exist_ok=True)
T=pd.read_pickle(HB+'/reads_targets.pkl'); S=pd.read_pickle(HB+'/reads_samples.pkl').index.tolist()[3:50][::-1]; RU=pd.read_pickle(HB+'/reads_runs.pkl'); K=15
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
enc=lambda s:int(''.join('%d%d'%divmod('ACGT'.index(c),2) for c in s),2)
def one(smp):
    f=f'{O}/{smp}.pk'
    if os.path.exists(f): return
    t=T[T.smp==smp].reset_index(drop=True); n=len(t); A=np.array([enc(x) for x in t.A]+[enc(rc(x)) for x in t.B],np.uint64); B=np.array([enc(x) for x in t.B]+[enc(rc(x)) for x in t.A],np.uint64); cnt=np.zeros((2*n,201),np.int32); bs=ctypes.c_int64(0)
    lib=ctypes.CDLL(SO); lib.scan.restype=ctypes.c_long; V=ctypes.c_void_p; lib.init(A.ctypes.data_as(V),B.ctypes.data_as(V),2*n); tot=0; nr=0; t0=time.time(); files=[u for q in RU[RU['sample']==smp].sort_values('gb',ascending=False).fastq_ftp for u in q.split(';')]
    from concurrent.futures import ThreadPoolExecutor
    C=4<<20
    def part(u,o,e):
        for k in range(40):
            try:
                d=urllib.request.urlopen(urllib.request.Request('https://'+u,headers={'Range':f'bytes={o}-{e-1}'}),timeout=60).read()
                if len(d)!=e-o: raise IOError('short')
                return d
            except Exception as x: time.sleep(1+min(k,8))
        raise IOError('gave up '+u)
    ex=ThreadPoolExecutor(14)
    for u in files:
        if tot>=CAP: break
        for k in range(20):
            try: size=int(urllib.request.urlopen(urllib.request.Request('https://'+u,method='HEAD'),timeout=60).headers['Content-Length']); break
            except Exception: time.sleep(2)
        size=min(size,int(CAP-tot)); ch=[(o,min(size,o+C)) for o in range(0,size,C)]; z=zlib.decompressobj(31); buf=b''; fut=[]; q=iter(ch)
        import collections; fut=collections.deque(ex.submit(part,u,*c) for _,c in zip(range(20),q))
        while fut:
            d=fut.popleft().result(); c0=next(q,None)
            if c0: fut.append(ex.submit(part,u,*c0))
            tot+=len(d); o=z.decompress(d)
            while z.eof and z.unused_data: v=z.unused_data; z=zlib.decompressobj(31); o+=z.decompress(v)
            buf+=o; ln=buf.count(b'\n'); c=ln-ln%4
            if c<4: continue
            i=len(buf)
            for _ in range(ln-c+1): i=buf.rfind(b'\n',0,i)
            h=buf[:i+1]; buf=buf[i+1:]; nr+=lib.scan(ctypes.c_char_p(h),ctypes.c_long(len(h)),cnt.ctypes.data_as(V),ctypes.byref(bs))
    pickle.dump(dict(smp=smp,t=t,cnt=cnt[:n]+cnt[n:],reads=nr,bases=bs.value,mb=tot/1e6,files=files),open(f+'.t','wb')); os.replace(f+'.t',f)
    c=cnt[:n]+cnt[n:]; print(smp,round(tot/1e6),'MB',round(bs.value/1e9,2),'Gb',round(time.time()-t0),'s',[(a_,int(d_),{int(k):int(c[i,k]) for k in np.flatnonzero(c[i])}) for i,(a_,d_) in enumerate(zip(t.test,t.d))],flush=True)
if __name__=='__main__':
    with Pool(int(sys.argv[4])) as p:
        for x in [p.apply_async(one,(q,)) for q in S]:
            try: x.get()
            except Exception as e: print('ERR',repr(e)[:200],flush=True)
    print('DONE',flush=True)
