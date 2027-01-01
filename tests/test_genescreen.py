"""Checks src/genescreen.py against plain matrix algebra on a small simulated data set: effects, both standard errors, set tests and random sets."""
import os,sys; os.environ.setdefault('OMP_NUM_THREADS','1'); import numpy as np
from scipy import sparse
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','src')); import genescreen as GS
rng=np.random.default_rng(1); n,m,h=300,60,.2; cl=rng.integers(0,25,n); C=rng.normal(size=(n,3)); q=np.linalg.qr(C)[0]; X=rng.normal(size=(n,m))+rng.normal(size=(n,5))@rng.normal(size=(5,m)); X-=q@(q.T@X); sd=np.sqrt((X**2).mean(0)); P=X/sd; y=P[:,3]*.3+rng.normal(size=n)+P@rng.normal(size=m)*.06; y=y-q@(q.T@y)
ev,EV=np.linalg.eigh(P.T@P/m); S=GS.Screen(P.astype(np.float32),sd,np.maximum(ev,0),EV,C,cl); r=S.families(y,h); I=np.eye(n); ng=S.ng; s2=r['s2']
Vi=np.linalg.inv(h*P@P.T/m+(1-h)*I)
for j in range(0,m,7):
    x=P[:,j]; V0=np.linalg.inv(h*(P@P.T-np.outer(x,x))/m+(1-h)*I); g=x@V0@x; b=x@V0@y/g; assert np.isclose(b/sd[j],r['b'][j],rtol=1e-3),'effect'; assert np.isclose(np.sqrt(s2/g),b*1/r['zm'][j],rtol=1e-3),'model error'
    u=x*(Vi@(y-b*x)); a=np.bincount(cl,u,minlength=ng); assert np.allclose(a,r['A'][:,j],atol=2e-3*np.abs(a).max()),'scores of clades'
    a=np.bincount(cl,x*(V0@(y-b*x)),minlength=ng); assert np.isclose(abs(b)/(np.sqrt((a**2).sum()*ng/(ng-1))/g),abs(r['zr'][j]),rtol=2e-3),'error robust to clades'
sets=[np.arange(0,8),np.array([3,10,20,31,40,41])]; M=sparse.csr_matrix((np.ones(14),(np.repeat([0,1],[8,6]),np.concatenate(sets))),shape=(2,m)); t=GS.pathways(S,r,M,rng.integers(100,900,m),nrand=50,nmore=60)
for i,J in enumerate(sets):
    v=P[:,J]@sd[J]; V0=np.linalg.inv(h*(P@P.T-P[:,J]@P[:,J].T)/m+(1-h)*I); g=v@V0@v; assert np.isclose(v@V0@y/g,t['b'][i],rtol=1e-3),'set effect'; assert np.isclose(np.sqrt(s2/g),t['se'][i],rtol=1e-3),'set error'
assert (t['p']>=1/61).all() and (t['p']<=1).all(); print('gene screen: identical to dense matrices')
