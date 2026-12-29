# streams Illumina reads of case-study strains from ENA and counts repeat-tract lengths between exact flanks
import sys,os,time,pickle,ctypes,zlib,urllib.request,numpy as np,pandas as pd
from multiprocessing import Pool
N=sys.argv[1]; D=N+'/reads'; S=pd.read_pickle(D+'/sel.pkl').groupby('case').head(6); S=S.iloc[np.argsort(S.groupby('case').cumcount().values,kind='stable')]; C=pd.read_pickle(N+'/case/CS.pkl').set_index(['case','asm']).ftp; W=18
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
enc=lambda s:int(''.join('%d%d'%divmod('ACGT'.index(c),2) for c in s),2)
def fa(b):
    o={}
    for r in b.decode().split('>')[1:]: h,q=r.split('\n',1); o[h.split()[0]]=q.replace('\n','').upper()
    return o
def one(x):
    case,asm,run,url=x; f=f'{D}/{asm}.pk'
    if os.path.exists(f): return
    try:
        a=pickle.load(open(f"{N}/case/an_{case.replace(' ','_')}.pk",'rb')); U,L=a['U'],a['L'].set_index('key'); gi=pickle.load(open(f"{N}/case/out_{case.replace(' ','_')}.pk",'rb'))['asms'].index(asm); U=U[U.gi==gi].copy(); U['alleles']=U.key.map(L.alleles); U['sw']=U.key.map(L.switch); U=U[U.alleles.notna()]
        st=U[(U.alleles==1)]; U=pd.concat([U[U.alleles>1],st.sample(min(len(st),400),random_state=1)])
        p=C[(case,asm)].replace('ftp://','https://').rstrip('/'); g=fa(zlib.decompress(urllib.request.urlopen(p+'/'+p.split('/')[-1]+'_genomic.fna.gz',timeout=90).read(),31)); allseq='#'.join(g.values()); allrc=rc(allseq); keep=[]
        for r in U.itertuples():
            s=g.get(r.acc); 
            if s is None or r.st<W: continue
            q=s[r.st:r.st+r.ln]; l=s[r.st-W:r.st]; e=s[r.st+r.ln:r.st+r.ln+W]
            if len(e)<W or set(l+e+q)-set('ACGT'): continue
            if any(allseq.count(z)+allrc.count(z)!=1 for z in (l,e)): continue
            keep.append((r.key,r.k,r.c,r.ln,r.ins,r.alleles,r.sw,q,l,e))
        n=len(keep); A=np.array([enc(k[8]) for k in keep]+[enc(rc(k[9])) for k in keep],np.uint64); B=np.array([enc(k[9]) for k in keep]+[enc(rc(k[8])) for k in keep],np.uint64); cnt=np.zeros((2*n,201),np.int32); bs=ctypes.c_int64(0)
        lib=ctypes.CDLL(N+'/src/readscan.so'); lib.scan.restype=ctypes.c_long; V=ctypes.c_void_p; lib.init(A.ctypes.data_as(V),B.ctypes.data_as(V),2*n); G=len(allseq); z=zlib.decompressobj(31); buf=b''; got=0; t0=time.time(); nr=0
        u0='https://'+url.split(';')[0]; tries=0; r=None
        while bs.value<20*G and got<1.6e8 and time.time()-t0<600:
            try:
                if r is None: r=urllib.request.urlopen(urllib.request.Request(u0,headers={'Range':'bytes=%d-'%got}),timeout=60); size=got+int(r.headers.get('Content-Length',0))
                d=r.read(1<<20)
                if not d and got<size: raise IOError('short')
            except Exception:
                tries+=1; r=None; time.sleep(4*tries)
                if tries>6: break
                continue
            if not d: break
            got+=len(d); o=z.decompress(d)
            while z.eof and z.unused_data: u=z.unused_data; z=zlib.decompressobj(31); o+=z.decompress(u)
            buf+=o; ln=buf.count(b'\n'); c=ln-ln%4
            if c<4: continue
            i=len(buf); 
            for _ in range(ln-c+1): i=buf.rfind(b'\n',0,i)
            h=buf[:i+1]; buf=buf[i+1:]; nr+=lib.scan(ctypes.c_char_p(h),ctypes.c_long(len(h)),cnt.ctypes.data_as(V),ctypes.byref(bs))
        pickle.dump(dict(case=case,asm=asm,run=run,cov=bs.value/G,reads=nr,mb=got/1e6,loci=keep,cnt=cnt[:n]+cnt[n:]),open(f+'.t','wb')); os.replace(f+'.t',f); print(case,asm,run,n,round(bs.value/G,1),round(got/1e6),round(time.time()-t0),flush=True)
    except Exception as e: print('ERR',case,asm,repr(e)[:200],flush=True)
if __name__=='__main__':
    with Pool(5) as p: p.map(one,list(zip(S.case,S.asm,S.run_accession,S.fastq_ftp)),chunksize=1)
    open(D+'/done','w').write('1')
