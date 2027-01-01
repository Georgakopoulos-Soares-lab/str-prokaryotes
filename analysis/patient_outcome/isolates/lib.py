import numpy as np,pandas as pd
from scipy import stats
def mh(q,y,x,strata):   # Mantel-Haenszel OR with RBG interval; q[x] bool
    R=S=a1=a2=a3=0; N=E=0
    for _,g in q.groupby(strata):
        a,b,c,e=(g[x]&(g[y]==1)).sum(),(g[x]&(g[y]==0)).sum(),(~g[x]&(g[y]==1)).sum(),(~g[x]&(g[y]==0)).sum(); m=a+b+c+e
        if not (a+b)*(c+e)*(a+c)*(b+e): continue
        r,s,p,w=a*e/m,b*c/m,(a+e)/m,(b+c)/m; R+=r; S+=s; a1+=p*r; a2+=p*s+w*r; a3+=w*s; N+=m; E+=a+b
    if R==0 or S==0: return (np.nan if N==0 else (0 if R==0 else np.inf)),np.nan,np.nan,int(N),int(E)
    o=R/S; v=a1/(2*R*R)+a2/(2*R*S)+a3/(2*S*S); return round(o,2),round(o*np.exp(-1.96*v**.5),2),round(o*np.exp(1.96*v**.5),2),int(N),int(E)
