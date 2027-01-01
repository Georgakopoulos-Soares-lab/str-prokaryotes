# Neighbour-joining tree from Mash distances and smallest number of gains and losses of an insertion on it
import numpy as np
def nj(names,D):
    """returns nested tuples (unrooted tree written with a trifurcation) and branch lengths in a dict keyed by node id"""
    D=np.array(D,float); nodes=[(n,) for n in names]; L={}; act=list(range(len(names))); nid=list(range(len(names))); T={i:[] for i in nid}; nxt=len(names); lab=dict(enumerate(names)); m=D.copy()
    ids=list(nid); adj=[]
    while len(ids)>2:
        n=len(ids); r=m.sum(1); Q=(n-2)*m-r[:,None]-r[None,:]; np.fill_diagonal(Q,np.inf); i,j=np.unravel_index(Q.argmin(),Q.shape)
        if i>j: i,j=j,i
        li=.5*m[i,j]+(r[i]-r[j])/(2*(n-2)); lj=m[i,j]-li; new=.5*(m[i]+m[j]-m[i,j]); adj+= [(nxt,ids[i],max(li,0)),(nxt,ids[j],max(lj,0))]
        k=[x for x in range(n) if x not in(i,j)]; mm=np.zeros((n-1,n-1)); mm[:-1,:-1]=m[np.ix_(k,k)]; mm[-1,:-1]=mm[:-1,-1]=new[k]; m=mm; ids=[ids[x] for x in k]+[nxt]; nxt+=1
    if len(ids)==2: adj.append((ids[0],ids[1],max(m[0,1],0)))
    return lab,adj
def rooted(lab,adj):
    """midpoint rooting: returns children dict and root"""
    N={}
    for a,b,l in adj: N.setdefault(a,[]).append((b,l)); N.setdefault(b,[]).append((a,l))
    def far(s):
        d={s:0}; pr={s:None}; st=[s]
        while st:
            x=st.pop()
            for y,l in N[x]:
                if y not in d: d[y]=d[x]+l; pr[y]=x; st.append(y)
        e=max((k for k in d if k in lab),key=lambda k:d[k]); return e,d,pr
    a,_,_=far(next(iter(lab))); b,d,pr=far(a); h=d[b]/2; x=b
    while pr[x] is not None and d[pr[x]]>h: x=pr[x]
    y=pr[x]
    if y is None: y=N[x][0][0]
    root='r'; ch={root:[x,y]}; st=[(x,y),(y,x)]
    while st:
        n,p=st.pop(); c=[z for z,_ in N[n] if z!=p]; ch[n]=c; st+=[(z,n) for z in c]
    return ch,root
def changes(ch,root,state):
    """state: node -> 1/0/None. Smallest number of changes, and fewest and most gains among the solutions with that number"""
    B=10000
    def run(sg):
        C={}
        st=[(root,0)]
        while st:
            n,v=st.pop()
            if v==0:
                st.append((n,1)); st+=[(c,0) for c in ch.get(n,[])]; continue
            k=ch.get(n,[])
            if not k:
                s=state.get(n); C[n]=(0,0) if s is None else ((0,np.inf) if s==0 else (np.inf,0)); continue
            o=[]
            for a in (0,1):
                t=0
                for c in k: t+=min(C[c][b]+((B+(sg if (a==0 and b==1) else 0)) if a!=b else 0) for b in (0,1))
                o.append(t)
            C[n]=tuple(o)
        return min(C[root])
    lo=run(1); hi=run(-1); n=int(round(lo/B)); return n,int(round(lo-n*B)),int(round(n*B-hi))
