
import ctypes,numpy as np,os,threading,http.client,ssl,time,urllib.parse,urllib.request
from isal import igzip
L=ctypes.CDLL(os.path.dirname(os.path.abspath(__file__))+'/strscan2.so')
L.strscan.restype=ctypes.c_int64; L.strscan.argtypes=[ctypes.c_char_p,ctypes.c_int64]+[ctypes.c_void_p,ctypes.c_int64,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int64,ctypes.c_void_p,ctypes.c_uint64,ctypes.c_int]
K=9;CM=64;HM=48;i8='<i8'
RD=np.dtype([('len',i8),('acgt',i8),('gc',i8),('n',i8,10),('bp',i8,10),('cov',i8),('hist',i8,(10,CM)),('homo',i8,(2,HM)),('sn',i8,10),('scov',i8),('shist',i8,(10,CM)),('shomo',i8,(2,HM))])
HD=np.dtype([('rec','<i4'),('start','<i4'),('len','<i4'),('k','<i2'),('copies','<i2'),('unit','<u4'),('strand','<u4'),('up','<u8'),('dn','<u8')])
L.recsize.restype=ctypes.c_int64; L.hitsize.restype=ctypes.c_int64
assert L.recsize()==RD.itemsize and L.hitsize()==HD.itemsize,(L.recsize(),RD.itemsize,L.hitsize(),HD.itemsize)
def scan(fa,seed=1,sim=1,maxh=400000,maxr=None):
    nr=fa.count(b'>') if maxr is None else maxr
    R=np.zeros(nr,RD); ho=np.zeros(2*nr,np.int64); H=np.zeros(maxh,HD); nh=np.zeros(1,np.int64)
    r=L.strscan(fa,len(fa),R.ctypes.data,nr,ho.ctypes.data,H.ctypes.data,maxh,nh.ctypes.data,seed,sim)
    return R[:r],[fa[a:a+b].decode('latin1') for a,b in ho[:2*r].reshape(-1,2)],H[:nh[0]].copy()
def fetch(url,tries=4):
    e=None
    for k in range(tries):
        try:
            with urllib.request.urlopen(url,timeout=60) as r: b=r.read()
            return igzip.decompress(b)
        except Exception as x:
            e=x
            if getattr(x,'code',0)==404: break
            time.sleep(1.5*(k+1))
    raise e
def base(p): p=p.rstrip('/'); return p+'/'+p.split('/')[-1]
