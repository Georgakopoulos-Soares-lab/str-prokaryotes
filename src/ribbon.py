# draws a protein ribbon from CA coordinates with matplotlib polygons (secondary structure from CA geometry)
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from scipy.interpolate import CubicSpline
def ss(ca):
    n=len(ca); s=np.array(['C']*n); d=lambda k:np.r_[np.linalg.norm(ca[k:]-ca[:-k],axis=1),np.full(k,99.)]
    d2,d3,d4=d(2),d(3),d(4); H=(abs(d2-5.5)<.7)&(abs(d3-5.3)<1.0)&(abs(d4-6.4)<1.3); E=(abs(d2-6.7)<.7)&(abs(d3-9.9)<1.2)
    for i in np.flatnonzero(H): s[i:i+4]='H'
    for i in np.flatnonzero(E):
        if (s[i:i+3]=='C').all() and i+3<n: s[i:i+3]='E'
    out=s.copy()   # drop very short elements
    i=0
    while i<n:
        j=i
        while j<n and s[j]==s[i]: j+=1
        if s[i]=='H' and j-i<5 or s[i]=='E' and j-i<4: out[i:j]='C'
        i=j
    return out
def view(ca,w=None,axis=None,spin=0,tilt=0):
    c=ca.mean(0) if w is None else (ca*w[:,None]).sum(0)/w.sum(); X=ca-c
    _,_,v=np.linalg.svd(X if w is None else X*w[:,None],full_matrices=False); M=v   # rows: longest axis first
    if np.linalg.det(M)<0: M=M*np.array([1,1,-1])[:,None]
    a,b=np.radians(spin),np.radians(tilt)
    Ry=np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]]); Rz=np.array([[np.cos(b),-np.sin(b),0],[np.sin(b),np.cos(b),0],[0,0,1]])
    return c,Rz@Ry@M
def ribbon(ax,ca,colors,rot,center,emph=None,scale=1.0,off=(0,0),S=6,wH=1.35,wE=1.35,wC=.32,flip=False,z=2,fade=.45,wemph=.8,lw=0,ec='#D9731A'):
    """colors: one colour per residue; emph: boolean per residue drawn thicker and on top"""
    n=len(ca); s=ss(ca); X=(ca-center)@rot.T; Y=X.copy(); 
    for i in range(1,n-1):
        if s[i]=='E': Y[i]=(X[i-1]+2*X[i]+X[i+1])/4
    b=np.zeros((n,3)); v=np.diff(X,axis=0); c=np.cross(v[:-1],v[1:]); b[1:-1]=c/np.maximum(np.linalg.norm(c,axis=1),1e-6)[:,None]; b[0]=b[1]; b[-1]=b[-2]
    for i in range(1,n):
        if b[i]@b[i-1]<0: b[i]=-b[i]
    for _ in range(2): b[1:-1]=(b[:-2]+2*b[1:-1]+b[2:])/4
    # helix: ribbon lies along the helix axis; strand: across it
    t=np.arange(n); u=np.linspace(0,n-1,(n-1)*S+1); P=CubicSpline(t,Y)(u); D=CubicSpline(t,Y)(u,1); B=np.stack([np.interp(u,t,b[:,k]) for k in range(3)],1); r=np.clip(np.floor(u+.5).astype(int),0,n-1)
    T=D/np.maximum(np.linalg.norm(D,axis=1),1e-6)[:,None]; B-= (B*T).sum(1)[:,None]*T; B/=np.maximum(np.linalg.norm(B,axis=1),1e-6)[:,None]
    N_=np.cross(T,B); Hx=np.array([q=='H' for q in s]); W=np.where(s=='H',wH,np.where(s=='E',wE,wC)).astype(float); W=np.interp(u,t,W); side=np.where((s[r]=='E')[:,None],N_,B)
    # arrow heads on strands
    i=0
    while i<n:
        j=i
        while j<n and s[j]==s[i]: j+=1
        if s[i]=='E':
            q=(u>=j-2.2)&(u<=j-.5); W[q]=np.interp(u[q],[j-2.2,j-.5],[wE*1.75,.15])
        i=j
    em=np.zeros(n,bool) if emph is None else np.asarray(emph)
    polys=[];cols=[];zz=[]; zr=(P[:,2].min(),P[:,2].max()); L=np.array([.35,.45,.82])
    for k in range(len(u)-1):
        rr=r[k]; e=em[rr]; w0,w1=W[k],W[k+1]
        if e and lw: continue
        thin=max(w0,w1)<.5 or e
        if thin:  # tube seen from any side: width across the view direction
            d2=P[k+1]-P[k]; nn=np.array([-d2[1],d2[0],0.]); nn/=max(np.linalg.norm(nn),1e-6); w=wemph if e else wC*1.15; a0=P[k]+nn*w; a1=P[k]-nn*w; b1=P[k+1]-nn*w; b0=P[k+1]+nn*w; sh=1.0
        else:
            a0=P[k]+side[k]*w0; a1=P[k]-side[k]*w0; b1=P[k+1]-side[k+1]*w1; b0=P[k+1]+side[k+1]*w1; nv=np.cross(a1-a0,b0-a0); nv/=max(np.linalg.norm(nv),1e-6); sh=.62+.38*abs(nv@L)
        zc=P[k,2]; f=(zc-zr[0])/max(zr[1]-zr[0],1e-6); c=np.array(to_rgb(colors[rr]))*sh; g=fade*(1-f)*(0.35 if e else 1); c=c*(1-g)+g
        polys.append(np.array([a0,a1,b1,b0])[:,:2]*(np.array([-1,1]) if flip else 1)*scale+np.array(off)); cols.append(np.clip(c,0,1)); zz.append(zc+(1.5 if e else 0))
    o=np.argsort(zz); pc=PolyCollection([polys[i] for i in o],facecolors=[cols[i] for i in o],edgecolors=[tuple(np.array(cols[i])*.82) for i in o],linewidths=.12,zorder=z,antialiaseds=True); ax.add_collection(pc)
    if lw and em.any():
        i0=0
        ix=np.flatnonzero(em[r]); 
        for g in np.split(ix,np.flatnonzero(np.diff(ix)>1)+1):
            Q=P[g[0]:g[-1]+2,:2]*(np.array([-1,1]) if flip else 1)*scale+np.array(off)
            ax.plot(Q[:,0],Q[:,1],color=tuple(np.array(to_rgb(ec))*.75),lw=lw+.5,solid_capstyle='round',solid_joinstyle='round',zorder=z+1); ax.plot(Q[:,0],Q[:,1],color=ec,lw=lw,solid_capstyle='round',solid_joinstyle='round',zorder=z+1.1)
    return (np.column_stack([P[:,0]*(-1 if flip else 1),P[:,1]])*scale+np.array(off))[::S]
