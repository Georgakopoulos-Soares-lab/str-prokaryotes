# streams AlphaFold proteome archives and keeps, per protein, sequence, pLDDT, CA coordinates and a burial count
import sys,os,tarfile,gzip,io,pickle,time,urllib.request,numpy as np
from multiprocessing import Pool
OUT=sys.argv[1]; L=sys.argv[2:]; A3=dict(ALA='A',ARG='R',ASN='N',ASP='D',CYS='C',GLN='Q',GLU='E',GLY='G',HIS='H',ILE='I',LEU='L',LYS='K',MET='M',PHE='F',PRO='P',SER='S',THR='T',TRP='W',TYR='Y',VAL='V')
def parse(t):
    q=[];b=[];ca=[];cb=[]; last=None
    for l in t.split('\n'):
        if l.startswith('ATOM'):
            w=l.split(); at=w[3]
            if at=='CA': q.append(A3.get(w[5],'X')); b.append(float(w[14])); ca.append((float(w[10]),float(w[11]),float(w[12]))); cb.append(ca[-1])
            elif at=='CB': cb[-1]=(float(w[10]),float(w[11]),float(w[12]))
    ca=np.array(ca,np.float32); cb=np.array(cb,np.float32); n=np.zeros(len(q),np.int16)
    for i in range(0,len(q),500): n[i:i+500]=(((cb[i:i+500,None]-cb[None])**2).sum(-1)<100).sum(1)-1
    return ''.join(q),np.round(b).astype(np.uint8),ca.astype(np.float32),n
def fetch(f):
    from concurrent.futures import ThreadPoolExecutor
    u='https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/'+f+'.tar'; p=f'{OUT}/{f}.tar'; n=0; C=8<<20
    for k in range(30):
        try: n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length']); break
        except Exception: time.sleep(2+k)
    with open(p,'wb') as h: h.truncate(n)
    def part(o):
        for k in range(40):
            try:
                d=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':f'bytes={o}-{min(n,o+C)-1}'}),timeout=60).read()
                if len(d)!=min(n,o+C)-o: raise IOError('short')
                fd=os.open(p,os.O_WRONLY); os.pwrite(fd,d,o); os.close(fd); return
            except Exception as e: time.sleep(1+min(k,8))
        raise IOError('gave up')
    with ThreadPoolExecutor(14) as ex: list(ex.map(part,range(0,n,C)))
    return p
def go(f):
    try: go_(f)
    except Exception as e: print('ERR',f,repr(e)[:200],flush=True)
def go_(f):
    o=f'{OUT}/{f}.pkl'
    if os.path.exists(o): return
    D={}; t0=time.time()
    p=fetch(f)
    with tarfile.open(p) as T:
        for m in T:
            if m.name.endswith('.cif.gz') and 'model' in m.name: D[os.path.basename(m.name).split('-model')[0]]=parse(gzip.decompress(T.extractfile(m).read()).decode())
    pickle.dump(D,open(o+'.t','wb'),4); os.replace(o+'.t',o); os.remove(p); print(f,len(D),round(time.time()-t0),flush=True)
with Pool(2) as p: p.map(go,L,chunksize=1)
print('DONE',flush=True)
