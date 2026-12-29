
# as clinscan.py, but each genome is appended to the result file in compressed form, so that a run can stop and go on
import sys,gzip,zlib,time,pickle,threading,ctypes as ct,numpy as np,http.client,os
from concurrent.futures import ThreadPoolExecutor
CL,tag,NT,frac=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); SRC=os.path.dirname(os.path.abspath(__file__))
lib=ct.CDLL(SRC+'/clinscan.so'); lib.run.restype=ct.c_int64
L=pickle.load(open(f'{CL}/{tag}_loci.pkl','rb')); J=[l.rstrip('\n').split('\t') for l in open(f'{CL}/{tag}_jobs.tsv')]
cod={c:i for i,c in enumerate('ACGT')}; nl=len(L); mask=(1<<20)-1; tab=np.zeros(mask+1,np.uint64); val=np.zeros(mask+1,np.int32); unit=np.zeros((nl,9),np.uint8); ul=np.zeros(nl,np.uint8); rf=np.zeros((nl,10),np.uint8)
def mix(x):
    M=(1<<64)-1; x^=x>>33; x=x*0xff51afd7ed558ccd&M; x^=x>>33; x=x*0xc4ceb9fe1a85ec53&M; x^=x>>33; return x
for i,(lf,u,rfl) in enumerate(L):
    c=0
    for q in lf: c=c<<2|cod[q]
    h=(mix(c)>>20)&mask
    while tab[h]: h=(h+1)&mask
    tab[h]=c+1; val[h]=i; ul[i]=len(u); unit[i,:len(u)]=[cod[q] for q in u]; rf[i]=[cod[q] for q in rfl]
P=lambda a:a.ctypes.data_as(ct.c_void_p); thr=ct.c_uint64(int(frac*2**64)); loc=threading.local(); lock=threading.Lock(); f=f'{CL}/{tag}_scan.bin'
def records(f):
    # name, compressed repeat lengths, sketch, bases
    if not os.path.exists(f): return
    with open(f,'rb') as h:
        while True:
            try: yield pickle.load(h)
            except (EOFError,pickle.UnpicklingError): return
have={r[0] for r in records(f)}; H=open(f,'ab'); bad=[]; t0=time.time(); nb=[0]
import urllib.request
def fetch(paths):
    # European mirror first, NCBI as the fallback
    err=None
    for k in range(6):
        u=paths[k%len(paths)] if k<4 else paths[-1]
        try: return urllib.request.urlopen(u,timeout=40).read()
        except Exception as e: err=repr(e)[:80]; time.sleep(.5+1.5*k)
    raise RuntimeError(err)
# optional patterns: file <tag>_grab.txt with name<TAB>regular expression, searched on both strands; the matches are kept
import re
GRAB=[(l.split('\t')[0],re.compile(l.rstrip('\n').split('\t')[1].encode())) for l in open(f'{CL}/{tag}_grab.txt')] if os.path.exists(f'{CL}/{tag}_grab.txt') else []
TB=bytes.maketrans(b'ACGTacgt',b'TGCAtgca')
def grab(fa):
    if not GRAB: return []
    q=b'N'.join(x.partition(b'\n')[2].replace(b'\n',b'') for x in fa.split(b'>')[1:]).upper(); r=q[::-1].translate(TB)
    return [(n,t[max(0,m.start()-45):m.end()+75].decode()) for n,x in GRAB for t in (q,r) for m in x.finditer(t)]
def one(j):
    a,path=j[0],j[1:]
    try:
        b=fetch(path); fa=gzip.decompress(b); out=np.zeros(nl,np.uint8); sk=np.zeros(60000,np.uint32); bp=ct.c_int64(0)
        ns=lib.run(fa,ct.c_int64(len(fa)),P(tab),P(val),ct.c_uint32(mask),P(unit),P(ul),P(rf),nl,P(out),thr,P(sk),ct.c_int64(60000),ct.byref(bp))
        rec=pickle.dumps((a,zlib.compress(out.tobytes(),6),np.unique(sk[:ns]).tobytes(),bp.value,grab(fa)))
        with lock: H.write(rec); H.flush(); nb[0]+=len(b); have.add(a)
    except Exception as e: bad.append((a,repr(e)[:80]))
todo=[j for j in J if j[0] not in have]
with ThreadPoolExecutor(NT) as ex:
    for n,q in enumerate(ex.map(one,todo),1):
        if n%100==0: print(n,len(todo),round(time.time()-t0),round(nb[0]/1e6),len(bad),flush=True)
print('DONE',len(have),len(bad),bad[:3],round(time.time()-t0),flush=True)
