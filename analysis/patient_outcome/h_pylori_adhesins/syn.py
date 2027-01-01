import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.path[:0]=[STR_WORK+'/outcome/h_pylori',STR_WORK+'/outcome/isolates']
import os; os.chdir(STR_WORK+'/outcome/h_pylori')
import re,mappy,pickle,pandas as pd,numpy as np,collections; from sw import S,G,rc,COD; from concurrent.futures import ProcessPoolExecutor
F={'HP0722':S[774451-1600:774451-60],'HP0725':rc(S[780924+60:780924+1600])}
RP=re.compile(r'(?:CT){3,}'); ST=re.compile(r'ATGAA[AG]AA[AG]')
def one(a):
    s={};n=None
    for l in open(f'g/{a}.fna'):
        if l[0]=='>': n=l[1:].split()[0]; s[n]=[]
        else: s[n].append(l.strip().upper())
    s={n:''.join(x) for n,x in s.items()}; al=mappy.Aligner(f'g/{a}.fna',preset='asm20',best_n=4,k=13,w=5); o={}
    for k,q in F.items():
        H=[h for h in al.map(q) if len(q)-h.q_en<150 and h.mlen>200]
        if not H: continue
        h=max(H,key=lambda h:h.mlen); c=s[h.ctg]; seg=c[h.r_en-40:h.r_en+1500] if h.strand>0 else rc(c[max(0,h.r_st-1500):h.r_st+40])
        m=next((m for m in ST.finditer(seg[:420])),None)
        if not m: o[k]=('nostart',len(seg)); continue
        p=m.start(); r=RP.search(seg[p:p+60]); z=p
        while z+3<=len(seg) and COD.get(seg[z:z+3])!='*': z+=3
        o[k]=('ok',p,(len(r.group())//2 if r else 0),(z-p)//3,z+3>len(seg),len(seg)-p,seg[p:p+400])
    return a,o
if __name__=='__main__':
    D=pd.read_pickle('D2.pkl')
    with ProcessPoolExecutor(3) as e: R=dict(e.map(one,D.index,chunksize=20))
    pickle.dump(R,open(STR_WORK+'/outcome/other_species/syn.pkl','wb')); old=pickle.load(open(STR_WORK+'/outcome/other_species/sab.pkl','rb'))
    for k in F:
        X=[r.get(k) for r in R.values()]; print(k,'no flank',sum(x is None for x in X),'nostart',sum(bool(x) and x[0]=='nostart' for x in X)); X=[x for x in X if x and x[0]=='ok']
        print(' n',len(X),'reps',sorted(collections.Counter(x[2] for x in X).items())); print(' by rep: open share',{r:(round(np.mean([x[3]>=100 or (x[4] and x[3]>=60) for x in X if x[2]==r]),2)) for r in range(0,15) if any(x[2]==r for x in X)}, 'short seg',sum(x[5]<250 for x in X))
        c=collections.Counter()
        for a,r in R.items():
            x=r.get(k); y=[z for z in old[a].get(k,[]) if z['rep']]
            if x and x[0]=='ok' and x[2] and y: c[(x[3]>=100,any(z['on'] for z in y))]+=1
        print(' agreement with first way',c)
