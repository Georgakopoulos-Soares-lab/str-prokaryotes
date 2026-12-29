import numpy as np,pandas as pd,ctypes,os,re,pickle
from scipy import stats,sparse
N=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PL=ctypes.CDLL(N+'/src/pic2.so'); PL.pic.restype=ctypes.c_double; PL.pic.argtypes=[ctypes.c_int64]+[ctypes.c_void_p]*4+[ctypes.c_double,ctypes.c_void_p,ctypes.c_int64,ctypes.c_int64,ctypes.c_void_p,ctypes.c_void_p]
def parse_nwk(s):
    par=[-1];bl=[0.];nm=[None];node=0
    for m in re.finditer(r"\(|\)|,|;|'(?:[^']|'')*'|:[^,();]+|[^,();:']+",s):
        t_=m.group()
        if t_=='(': par.append(node);bl.append(0.);nm.append(None);node=len(par)-1
        elif t_==',': par.append(par[node]);bl.append(0.);nm.append(None);node=len(par)-1
        elif t_==')': node=par[node]
        elif t_==';': break
        elif t_[0]==':': bl[node]=float(t_[1:])
        else: nm[node]=t_.strip("'")
    return np.array(par),np.array(bl),nm

TB=parse_nwk(open(N+'/bac.tree').read()); TA=parse_nwk(open(N+'/ar.tree').read())
def join(a,b,d=0.5):
    n=len(a[0]); par=np.concatenate([[-1],np.where(a[0]<0,0,a[0]+1),np.where(b[0]<0,0,b[0]+1+n)]); bl=np.concatenate([[0],a[1],b[1]]); bl[1]=d; bl[1+n]=d; return par,bl,[None]+a[2]+b[2]
TR=join(TB,TA); tipi={nm:i for i,nm in enumerate(TR[2]) if nm and nm[:3] in('RS_','GB_')}
class Tree:
    def __init__(s,tips):
        par,bl,_=TR; idx=np.array([tipi[t] for t in tips]); keep={}; 
        # pruned subtree: mark ancestors, collapse single-child nodes
        mark=np.zeros(len(par),bool)
        for i in idx:
            while i>=0 and not mark[i]: mark[i]=True; i=par[i]
        nodes=np.flatnonzero(mark); nch=np.zeros(len(par),int)
        for i in nodes:
            if par[i]>=0: nch[par[i]]+=1
        istip=np.zeros(len(par),bool); istip[idx]=True; P=par.copy(); B=bl.copy()
        # nodes are created parent-first, so par[i]<i ; collapse going down
        up=np.arange(len(par)); acc=np.zeros(len(par)); root=None; newpar={}
        dep=np.zeros(len(par))
        order=[]
        for i in nodes:
            q=par[i]; 
            if q>=0: 
                dep[i]=dep[q]+bl[i]
            k=istip[i] or nch[i]>1
            anc=up[q] if q>=0 else -1; 
            if k:
                newpar[i]=anc if root is not None else -1; acc[i]=dep[i]-(dep[anc] if root is not None else dep[i]); up[i]=i
                if root is None: root=i; 
                order.append(i)
            else: up[i]=anc if q>=0 and root is not None else -1
        order=order[::-1]; pos={i:j for j,i in enumerate(order)}; m=len(order); s.m=m; s.par=np.array([pos[newpar[i]] if newpar[i]>=0 else -1 for i in order],np.int64); s.bl=np.array([acc[i] for i in order],float); d0=dep[root]
        s.h=np.array([dep[i]-d0 for i in order],float); ti={i:j for j,i in enumerate(idx)}; s.tip=np.array([ti.get(i,-1) for i in order],np.int64); s.n=len(idx); sc=s.h[s.tip>=0].mean(); s.bl/=sc; s.h/=sc
        assert (s.par[:-1]>np.arange(m-1)).all()
    def pic(s,X,lam):
        X=np.ascontiguousarray(X,float); X=X[:,None] if X.ndim==1 else X; C=np.empty((s.n-1,X.shape[1])); ld=PL.pic(s.m,s.par.ctypes.data,s.bl.ctypes.data,s.h.ctypes.data,s.tip.ctypes.data,lam,X.ctypes.data,s.n,X.shape[1],C.ctypes.data); return C,ld

ordlab=None
def pic_(s,X,lam):
    X=np.ascontiguousarray(X,float); X=X[:,None] if X.ndim==1 else X; C_=np.empty((s.n-1,X.shape[1])); s.node=np.empty(s.n-1,np.int64); ld=PL.pic(s.m,s.par.ctypes.data,s.bl.ctypes.data,s.h.ctypes.data,s.tip.ctypes.data,lam,X.ctypes.data,s.n,X.shape[1],C_.ctypes.data,s.node.ctypes.data); return C_,ld
Tree.pic=pic_

def clusters(T,tips):
    if getattr(T,'cl',None) is not None: return T.cl
    T.pic(np.zeros(T.n),.5); lo=ordlab.reindex(tips); O_=pd.factorize(lo['order'])[0]; K_=pd.factorize(lo['class'])[0]; F_=pd.factorize(lo['phylum'])[0]; m=T.m; res=[]
    for arr in (O_,K_,F_):
        a=np.full(m,-2); 
        for i in range(m):
            if T.tip[i]>=0: a[i]=arr[T.tip[i]] if a[i]==-2 else a[i]
            q=T.par[i]
            if q>=0: a[q]=a[i] if a[q]==-2 else (a[q] if a[q]==a[i] else -1)
        res.append(a[T.node])
    o_,k_,f_=res; T.cl=pd.factorize(np.where(o_>=0,'o'+o_.astype(str).astype(object),np.where(k_>=0,'k'+k_.astype(str).astype(object),np.where(f_>=0,'f'+f_.astype(str).astype(object),'deep'))))[0]; return T.cl
GRID=np.r_[0,.05,.1,.2,.3,.4,.5,.6,.7,.8,.85,.9,.93,.95,.97,.98,.99]
def gls(T,y,X,tips,lam=None,grid=GRID):
    best=None; D_=np.column_stack([y,X])
    for l in (grid if lam is None else [lam]):
        C_,ld=T.pic(D_,l); yc,Xc=C_[:,0],C_[:,1:]; b,_,_,_=np.linalg.lstsq(Xc,yc,rcond=None); r=yc-Xc@b; rss=r@r; ll=-.5*T.n*np.log(rss/T.n)-.5*ld
        if best is None or ll>best[0]: best=(ll,l,b,r,Xc)
    ll,l,b,r,Xc=best; df=T.n-1-Xc.shape[1]; XtX=np.linalg.inv(Xc.T@Xc); se=np.sqrt(np.diag(XtX)*(r@r)/df); cl=clusters(T,tips); ng=cl.max()+1; S_c=np.zeros((ng,Xc.shape[1])); np.add.at(S_c,cl,Xc*r[:,None]); cr=np.sqrt(np.diag(XtX@(S_c.T@S_c)@XtX)*ng/(ng-1)*(T.n-1)/df); 
    return dict(lam=l,b=b,se=se,cr=cr,p0=2*stats.t.sf(abs(b/se),df),p=2*stats.t.sf(abs(b/cr),min(df,ng-1)),n=T.n,G=ng,ll=ll,res=r)

z=lambda v:(v-np.nanmean(v))/np.nanstd(v)
def fit(d,y,tr=(),lam=None,cov=('ls','gz','gz2'),grid=GRID):
    d=d.assign(ls=np.log2(d.bp)); d=d[d[[y]+list(tr)+['gcf','ls']+[c for c in cov if c in d]].notna().all(axis=1)]; g=z(d.gcf.values); cv={'ls':z(d.ls.values),'gz':g,'gz2':g**2}
    X=np.column_stack([z(d[t].values.astype(float)) if d[t].nunique()>2 else d[t].values.astype(float) for t in tr]+[cv[c] if c in cv else d[c].values.astype(float) for c in cov]); tips=list(d.tip); r=gls(Tree(tips),d[y].values,X,tips,lam=lam,grid=grid); r['sd']=[d[t].std() if d[t].nunique()>2 else 1 for t in tr]+[d.ls.std()]; r['SE']=np.maximum(r['se'],r['cr']); r['P']=np.maximum(r['p0'],r['p']); r['index']=d.index; return r
