import ctypes,numpy as np,os
L=ctypes.CDLL(os.path.dirname(os.path.abspath(__file__))+'/agg.so')
i8='<i8'
AD=np.dtype([('len',i8),('acgt',i8),('gc',i8),('nctg',i8),('nctg1k',i8),('sl2','<f8'),('T',i8,(4,4)),('n',i8,10),('bp',i8,10),('edge',i8,10),('hist','<i4',(10,32)),('homo','<i4',(2,32)),('name0',i8),('nameln',i8)])
HD=np.dtype([('rec','<i4'),('start','<i4'),('len','<i4'),('k','<i2'),('copies','<i2'),('unit','<u4'),('strand','<u4'),('up','<u8'),('dn','<u8'),('ctg',i8),('clen',i8)])
L.aggsize.restype=L.hsize.restype=L.aggscan.restype=ctypes.c_int64
L.aggscan.argtypes=[ctypes.c_char_p,ctypes.c_int64,ctypes.c_int,ctypes.c_void_p,ctypes.c_int64,ctypes.c_void_p,ctypes.c_int64,ctypes.c_void_p,ctypes.c_void_p]
assert L.aggsize()==AD.itemsize and L.hsize()==HD.itemsize,(L.aggsize(),AD.itemsize,L.hsize(),HD.itemsize)
def scan(fa,mode=1,maxr=20000,maxh=None):
    maxr=1 if mode==0 else maxr; maxh=maxh or max(5000,len(fa)//2000); R=np.zeros(maxr,AD); H=np.zeros(maxh,HD); nh=np.zeros(1,np.int64); sn=np.zeros(1,np.int64)
    r=L.aggscan(fa,len(fa),mode,R.ctypes.data,maxr,H.ctypes.data,maxh,nh.ctypes.data,sn.ctypes.data)
    if nh[0]>=maxh or (mode and r>=maxr): return scan(fa,mode,maxr*4,maxh*4)
    R=R[:r].copy(); return R,[fa[a:a+b].decode('latin1') for a,b in zip(R['name0'],R['nameln'])],H[:nh[0]].copy(),int(sn[0])
# expected number of tracts per position under a first-order Markov chain, in closed form
def _G(P,pi,k,L0):  # all words of length k whose periodic extension covers L0 bases and starts a maximal run
    n=P.shape[0]; c=[(L0-2-j)//k+1 if L0-2-j>=0 else 0 for j in range(k)]
    M=np.broadcast_to(np.eye(4),(n,4,4)).copy()
    for j in range(k-1): M=M@(P**c[j])
    w=np.swapaxes(P,1,2)**c[k-1]                       # w[a,z]=P[z,a]^c
    with np.errstate(divide='ignore',invalid='ignore'): lb=1-np.where(pi[:,:,None]>0,pi[:,None,:]*np.swapaxes(P,1,2)/pi[:,:,None],0)
    return (pi[:,:,None]*M*w*lb)
def expect(T,k,L0,split=False):
    T=np.asarray(T,float).reshape(-1,4,4); P=T/np.maximum(T.sum(2,keepdims=True),1); pi=T.sum(2)/np.maximum(T.sum((1,2)),1)[:,None]
    def pr(d): return _G(P,pi,d,L0).sum((1,2))-sum(pr(e) for e in range(1,d) if d%e==0)
    if split: g=np.diagonal(_G(P,pi,1,L0),axis1=1,axis2=2); return g[:,0]+g[:,3],g[:,1]+g[:,2]
    return pr(k)
LMIN={1:10,2:10,3:10,**{k:3*k for k in range(4,10)}}
