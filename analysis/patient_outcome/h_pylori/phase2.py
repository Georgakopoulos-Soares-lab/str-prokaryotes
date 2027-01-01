import mappy,pickle,re,os,numpy as np,pandas as pd,collections; from concurrent.futures import ProcessPoolExecutor
from sw import Q,COD,rc
O,INF=pickle.load(open('O.pkl','rb')); U=120
T={}
for k,(q,L,r) in Q.items():
    r=[(p,x) for p,x in r if 0<=p<.4*L and (3 if len(set(x))>1 and len(x)%3==0 and False else 1)]
    if not r or L<300: continue
    e=max(p+len(x) for p,x in r)+15; e=(e+2)//3*3; body=q[U+e:U+min(L,e+900)]
    if len(body)<150: continue
    T[k]=(min(p for p,_ in r),e,body)
KEEP='HP0464 HP_1353 HP0009 HP0855 HP0217 HP0379 HP0651 HP0896 HP0903m HP0638 HP_0991 HP0915'.split(); T={k:T[k] for k in KEEP if k in T}; ST={k:{'ATG',Q[k][0][U:U+3]} for k in T}
def one(a):
    s={}
    for l in open(f'g/{a}.fna'):
        if l[0]=='>': n=l[1:].split()[0]; s[n]=[]
        else: s[n].append(l.strip().upper())
    s={n:''.join(x) for n,x in s.items()}; al=mappy.Aligner(f'g/{a}.fna',preset='asm20',best_n=5,k=13,w=5); o={}
    for k,(p0,e,b) in T.items():
        H=[h for h in al.map(b) if h.mlen>.45*len(b) and h.mlen/h.blen>.8]
        if not H: continue
        h=max(H,key=lambda h:h.mlen); c=s[h.ctg]; up=e+260
        if h.strand>0: x=h.r_st; off=min(up,x); seg=c[x-off:x+(h.r_en-h.r_st)]
        else: x=h.r_en; off=min(up,len(c)-x); seg=rc(c[x-(h.r_en-h.r_st):x+off])
        if off<e+30: continue
        fr=h.q_st%3; i=off+(3-fr)%3        # first body base in the codon frame of the gene
        # go upstream in this frame to the first stop
        j=i-3; start=None; reach=0
        while j>=0:
            cd=seg[j:j+3]
            if cd in('TAA','TAG','TGA'): break
            if cd in ST[k] and abs((off-j-h.q_st)-e)<=66: start=j
            j-=3
        d=off-(j+3)-h.q_st               # open bases upstream of the body
        best=(off-start) if start is not None else 0
        # body itself open?
        z=0; t=i
        while t<len(seg)-2 and COD.get(seg[t:t+3])!='*': t+=3; z+=1
        o[k]=(best-h.q_st>=e-p0+3, z*3>=.8*(h.r_en-h.r_st))   # start codon before the repeat, in frame with the body
    return a,o
if __name__=='__main__':
    D=pd.read_pickle('D2.pkl'); print(len(T),'genes with an early repeat')
    with ProcessPoolExecutor(3) as e: R=dict(e.map(one,D.index,chunksize=20))
    pickle.dump((R,{k:(INF[k][2],INF[k][3],INF[k][1]) for k in T}),open('phase2.pkl','wb'))
    on=pd.Series({a:o['HP0638'][0] for a,o in R.items() if 'HP0638' in o}); b=D.on.dropna().astype(bool); i=on.index.intersection(b.index); print('oipA agreement of the two ways',(on[i]==b[i]).mean(),len(i))
    print(pd.Series({k+' '+INF[k][2]:np.mean([o[k][0] for o in R.values() if k in o]) for k in T}).round(2).sort_values().to_string())
