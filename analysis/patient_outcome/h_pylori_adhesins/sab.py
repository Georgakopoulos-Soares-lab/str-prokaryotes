import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys; sys.path[:0]=[STR_WORK+'/outcome/h_pylori',STR_WORK+'/outcome/isolates']
import os; os.chdir(STR_WORK+'/outcome/h_pylori')
import re,mappy,pickle,pandas as pd,numpy as np; from sw import S,G,rc,COD; from concurrent.futures import ProcessPoolExecutor
RP=re.compile(r'(?:CT){3,}|(?:TC){3,}|(?:AG){3,}')
B={}
for k in('HP0725','HP0722','HP0638','HP0009','HP0896','HP1243','HP1177','HP0477'):
    g=G.get(k) or G.get(k.replace('HP','HP_')); 
    if not g: print('no',k);continue
    q=S[g['s']-150:g['e']+150]; q=q if g['st']=='+' else rc(q); 
    if __name__=='__main__': print(k,g['name'],g['e']-g['s'],q[100:260])
    B[k]=q[150+150:150+1200]
def one(a):
    s={};n=None
    for l in open(f'g/{a}.fna'):
        if l[0]=='>': n=l[1:].split()[0]; s[n]=[]
        else: s[n].append(l.strip().upper())
    s={n:''.join(x) for n,x in s.items()}; al=mappy.Aligner(f'g/{a}.fna',preset='asm20',best_n=8,k=11,w=4); H=[]
    for k,b in B.items():
        for h in al.map(b):
            if h.mlen>.4*len(b) and h.q_st<400: H.append((h.mlen/h.blen,h.mlen,k,h))
    # each place in the genome belongs to the gene that it matches best
    out={}
    H.sort(key=lambda z:-z[1]*z[0]); used=[]
    for idn,ml,k,h in H:
        p=(h.r_st+h.r_en)//2
        if any(c==h.ctg and abs(p-q)<1200 for c,q in used): continue
        used.append((h.ctg,p))
        if k not in('HP0725','HP0722'): continue
        c=s[h.ctg]; seg=c[max(0,h.r_st-700):h.r_en] if h.strand>0 else rc(c[h.r_st:h.r_en+700]); body=len(seg)-(h.r_en-h.r_st)
        up=seg[:body+60]; M=[m for m in RP.finditer(up)]
        # frame of the gene: longest open frame through the matched body
        fr=max(range(3),key=lambda f:next((t for t in range(body+f,len(seg)-2,3) if COD.get(seg[t:t+3])=='*'),len(seg)))
        t=body+fr; st=None; starts=[]
        while t>=0 and COD.get(seg[t:t+3])!='*':
            if seg[t:t+3]=='ATG': starts.append(t)
            t-=3
        z=next((t for t in range(body+fr,len(seg)-2,3) if COD.get(seg[t:t+3])=='*'),len(seg))
        m=None
        if M: m=max(M,key=lambda m:(len(m.group()),m.start()))
        rp=(m.start(),m.end(),len(m.group())//2) if m else None
        ctx=seg[max(0,m.start()-45):m.end()+15] if m else None
        out.setdefault(k,[]).append(dict(id=round(idn,3),rep=rp[2] if rp else 0,on=bool(rp and any(0<rp[0]-x<=45 for x in starts)),openbody=(z-body)/(len(seg)-body),d=body-(rp[1] if rp else 0),ctx=ctx,atg=min([rp[0]-x for x in starts if x<rp[0]],default=None) if rp else None,noATG=not starts))
    return a,out
if __name__=='__main__':
    D=pd.read_pickle('D2.pkl'); I=list(D.index)[:int(sys.argv[1])] if len(sys.argv)>1 else list(D.index)
    with ProcessPoolExecutor(3) as e: R=dict(e.map(one,I,chunksize=20))
    pickle.dump(R,open(STR_WORK+'/outcome/other_species/sab.pkl','wb')); import collections
    for k in('HP0725','HP0722'):
        L=[x for r in R.values() for x in r.get(k,[])]; print(k,'copies',collections.Counter(len(r.get(k,[])) for r in R.values()),'on',np.mean([x['on'] for x in L]),'rep',sorted(collections.Counter(x['rep'] for x in L).items()),'atg',collections.Counter(x['atg'] for x in L if x['on']).most_common(8),'d',np.percentile([x['d'] for x in L if x['rep']],[5,50,95]))
        for x in L[:8]: print(x)
