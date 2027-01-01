import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import mappy,pickle,pandas as pd,numpy as np,os,re,collections,sys; from concurrent.futures import ProcessPoolExecutor
from sw import Q,COD,S,rc,G
O,_=pickle.load(open('O.pkl','rb')); q0=Q['HP0638'][0]; U=120
c=collections.Counter(('missing' if 'HP0638' not in o else ('edge' if o['HP0638'][0]<0 else ('nostart' if o['HP0638'][1] not in('ATG','GTG','TTG') else 'ok'))) for o in O.values()); print(c)
def tr(s):
    o=''
    for i in range(0,len(s)-2,3):
        a=COD.get(s[i:i+3],'X')
        if a=='*': return o
        o+=a
    return o+'>'
RX=re.compile(r'ATG[ACGT]{12,30}?((?:[CT]T|TC|CC){4,20})')
def one(acc):
    C=[]
    for l in open(f'g/{acc}.fna'):
        if l[0]=='>': C.append([])
        else: C[-1].append(l.strip().upper())
    C=[''.join(x) for x in C]; fa=f'{STR_WORK}/outcome/tmp/o_{acc}.fa'; open(fa,'w').write(''.join(f'>{i}\n{x}\n' for i,x in enumerate(C))); al=mappy.Aligner(fa,preset='asm20',best_n=5,k=13,w=5); os.remove(fa)
    # body of the gene (from codon 40 on) anchors it; then look upstream for the start
    b=q0[U+120:U+918]; H=[h for h in al.map(b) if h.mlen>350]
    if not H: return acc,('nobody',)
    h=max(H,key=lambda h:h.mlen); s=C[int(h.ctg)]
    if h.strand>0: a=h.r_st-h.q_st; seg=s[max(0,a-260):a+900]; off=min(260,a)
    else: a=h.r_en+h.q_st; seg=rc(s[max(0,a-900):a+260]); off=min(260,len(s)-a)
    # start codon: ATG AAA AAA .. within 60-200 bases before codon 40
    win=seg[max(0,off-200):off]; base=max(0,off-200); m=[x.start()+base for x in re.finditer(r'ATG(?=AA[AG]AA[AG])',win)]
    if not m: return acc,('nostart',round(h.mlen/h.blen,3),win[-150:])
    best=max(m,key=lambda i:(i>=off-160 and i<=off-90, len(tr(seg[i:])))); p=tr(seg[best:]); reg=seg[best:best+70]; k=max(re.findall(r'(?:CT){2,}',reg) or [''],key=len)
    return acc,('ok',round(h.mlen/h.blen,3),len(p),p.endswith('>'),len(k)//2,reg)
if __name__=='__main__':
    A=list(O); 
    with ProcessPoolExecutor(4) as e: R=dict(e.map(one,A,chunksize=20))
    pickle.dump(R,open('oip.pkl','wb')); print(collections.Counter(r[0] for r in R.values())); ok={a:r for a,r in R.items() if r[0]=='ok'}
    print(collections.Counter(min(r[2]//50*50,400) for r in ok.values())); print(pd.crosstab(pd.Series({a:r[4] for a,r in ok.items()}),pd.Series({a:r[2]>250 for a,r in ok.items()})))
    f=sum(1 for a,r in ok.items() if O[a].get('HP0638',(-1,))[0]>=0 and (r[2]>250)==(O[a]['HP0638'][0]>250)); g=sum(1 for a,r in ok.items() if O[a].get('HP0638',(-1,))[0]>=0 ); print('agree with first way',f,g); print([r[5] for r in list(ok.values())[:6]]); print([r for r in R.values() if r[0]=='nostart'][:3])
