import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import sys,os,pickle,mappy,hashlib,zipfile,subprocess,re,json,time; from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
import pandas as pd
rc=mappy.revcomp; K,ML=pickle.load(open(sys.argv[2],'rb')); STOP={'TAA','TAG','TGA'}
def frame(b):
    best=(0,-1)
    for f in range(8):
        t=f
        while t+3<=len(b) and b[t:t+3] not in STOP: t+=3
        if t-f>best[1]: best=(f,t-f)
    return best
for t in K: t['fr'],t['open']=frame(t['body'])
def one(x):
    a,txt=x; s={}
    for l in txt.split('\n'):
        if l[:1]=='>': n=l[1:].split()[0]; s[n]=[]
        elif l: s[n].append(l.strip().upper())
    s={n:''.join(v) for n,v in s.items()}; fa=f'/dev/shm/{a}.fa'; open(fa,'w').write(''.join(f'>{n}\n{v}\n' for n,v in s.items())); al=mappy.Aligner(fa,preset='asm20',best_n=3,k=13,w=6); os.remove(fa); o={}
    for i,t in enumerate(K):
        b=t['body']; H=[h for h in al.map(b) if h.mlen>.6*len(b) and h.q_st<40 and h.mlen/h.blen>.8]
        if not H: continue
        h=max(H,key=lambda h:h.mlen); c=s[h.ctg]; up=min(t['p']+400,2000)
        if h.strand>0: seg=c[max(0,h.r_st-up):h.r_en]; off=min(up,h.r_st)
        else: seg=rc(c[h.r_st:h.r_en+up]); off=min(up,len(c)-h.r_en)
        # reading frame of the gene after the tract, then back upstream through the tract
        j=off+(t['fr']-h.q_st)%3; e=j
        z=j
        while z+3<=len(seg) and seg[z:z+3] not in STOP: z+=3
        while j-3>=0 and seg[j-3:j] not in STOP: j-=3
        st=[q for q in range(j,off,3) if seg[q:q+3] in('ATG','GTG','TTG')]
        u=seg[max(0,off-h.q_st-6-60):off+15]; un=t['tract']; k=len(set(un[:9]))
        rx=(un[0]+'{5,}') if k==1 else None
        if rx: m=max(re.finditer(rx,u),key=lambda m:len(m.group()),default=None); n=len(m.group()) if m else 0
        else:
            m=max(re.finditer(r'([ACGT]{2,8}?)\1{2,}',u),key=lambda m:len(m.group()),default=None); n=len(m.group())//len(m.group(1)) if m else 0
        o[i]=(n,off-(st[0] if st else off),z-e,off-h.q_st>=t['p']+3,round(h.mlen/h.blen,3))
    M=[]
    for g,b in ML.items():
        h=max((h for h in al.map(b) if h.mlen>.7*len(b)),key=lambda h:h.mlen,default=None)
        if not h or h.r_en-h.r_st!=len(b): M.append(None); continue
        w=s[h.ctg][h.r_st:h.r_en]; M.append(hashlib.md5((w if h.strand>0 else rc(w)).encode()).hexdigest()[:8])
    return a,(o,M,sum(map(len,s.values())),len(s))
def get(b):
    z=f'{STR_WORK}/outcome/other_species/dl_{b[0]}.zip'
    for _ in range(8):
        subprocess.run(['curl','-s','--http1.1','-m','60','--speed-limit','20000','--speed-time','15','-o',z,'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+'%2C'.join(b)+'/download?include_annotation_type=GENOME_FASTA'])
        try: Z=zipfile.ZipFile(z); r=[(n.split('/')[-2],Z.read(n).decode()) for n in Z.namelist() if n.endswith('.fna')]; os.remove(z); return r
        except Exception: time.sleep(3)
    return []
if __name__=='__main__':
    sel,_,out,sh,n=sys.argv[1:6]; sh=int(sh);n=int(n); out=f'{out}.{sh}'; A=pd.read_pickle(sel).acc.tolist()[sh::n]; R=pickle.load(open(out,'rb')) if os.path.exists(out) else {}; A=[a for a in A if a not in R]; t0=time.time()
    from queue import Queue; from threading import Thread; q=Queue(2); Bt=[A[i:i+15] for i in range(0,len(A),15)]
    def dl():
        for b in Bt: q.put(get(b))
        q.put(None)
    Thread(target=dl,daemon=True).start(); k=0
    while (r:=q.get()) is not None:
        for x in r:
            try: a,v=one(x); R[a]=v
            except Exception as e: print(x[0],repr(e)[:80])
        k+=1
        if k%5==0: pickle.dump(R,open(out+'.t','wb')); os.replace(out+'.t',out); print(len(R),round(time.time()-t0),flush=True)
    pickle.dump(R,open(out,'wb')); print('done',len(R),flush=True)
