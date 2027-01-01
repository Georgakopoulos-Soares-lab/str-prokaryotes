import re,os
from moblib import *
E='GGTTCTTGGCAACTTTTGG'
def ok(w): return len(w)==19 and sum(a!=b for a,b in zip(w,E))<=4
def f(p):
    d=fna(p); out=[]
    for c,s in d.items():
        a=[m.start() for m in re.finditer('(?=GGTTCTT|GGCTCTT)',s) if ok(s[m.start():m.start()+19])]
        b=[m.start()+7 for m in re.finditer('(?=AAGAACC|AAGAGCC)',s) if ok(rc(s[max(0,m.start()-12):m.start()+7]))]
        for x in a:
            y=[y for y in b if x+60<y<x+5000]
            if y:
                y=y[0]; t=max((n for n in range(6,10) if s[x-n:x]==s[y:y+n]),default=0)
                near=[n for n in (8,) if sum(i!=j for i,j in zip(s[x-8:x],s[y:y+8]))<=1]
                out.append((c,x,y,y-x,t,bool(near),s[x-8:x],s[y:y+8],s[x:y] if y-x<4000 else ''))
    return os.path.basename(p)[:15],out
