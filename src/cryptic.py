
# download the per-isolate variant files of the CRyPTIC compendium and keep position, alleles, filter, read support
import sys,gzip,zlib,time,pickle,urllib.request,pandas as pd,threading
from concurrent.futures import ThreadPoolExecutor
AM=sys.argv[1]; NT=int(sys.argv[2]); C='https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/'
T=pd.read_csv(AM+'/reuse.csv'); T=T[T.VCF.notna()]; import os
f=AM+'/calls.pkl'; D=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
todo=[(u,v) for u,v in zip(T.UNIQUEID,T.VCF) if u not in D]; t0=time.time(); lock=threading.Lock(); bad=[]
def one(x):
    u,v=x
    for k in range(6):
        try:
            b=urllib.request.urlopen(C+v.replace('../',''),timeout=25).read(); s=gzip.decompress(b).decode(); break
        except Exception as e: time.sleep(1.5*(k+1)); err=repr(e)[:100]
    else: bad.append((u,err)); return
    out=[]; dep=None
    for l in s.split('\n'):
        if l.startswith('##minosMeanReadDepth'): dep=float(l.split('=')[1])
        if not l or l[0]=='#': continue
        c=l.split('\t'); fm=dict(zip(c[8].split(':'),c[9].split(':'))); g=fm.get('GT','.')
        out.append('\t'.join((c[1],c[3],c[4],c[6],g,fm.get('FRS',''),fm.get('DP',''))))
    z=zlib.compress('\n'.join(out).encode(),6)
    with lock: D[u]=(dep,z)
def save():
    with lock: d=dict(D)
    pickle.dump(d,open(f+'.t','wb')); os.replace(f+'.t',f)
with ThreadPoolExecutor(NT) as ex:
    fs=[ex.submit(one,x) for x in todo]; n=0; last=time.time()
    for q in fs:
        q.result(); n+=1
        if n%200==0: print(n,len(todo),round(time.time()-t0),len(bad),flush=True)
        if time.time()-last>60: save(); last=time.time()
save(); print('DONE',len(D),len(bad),bad[:5],round(time.time()-t0),flush=True)
