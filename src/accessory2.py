
# core and accessory genes: looser protein clusters, and expected repeat numbers from the dinucleotide content of each gene group
import sys,os,pickle,collections,subprocess,shutil,glob,numpy as np,pandas as pd
N,case,mm=sys.argv[1:4]; sys.path.insert(0,N+'/src'); import cases,agglib as AG
from isal import igzip
k_=case.replace(' ','_'); d=pickle.load(open(f'{N}/scr/acc_{k_}.pkl','rb')); R=d['R']; cl=d['cl']; asms=d['asms']; n=len(asms); CD=N+'/case'; nclu=len(d['f'])
best={}; off=np.searchsorted(R[:,0],np.arange(n+1))
for gi,a in enumerate(asms):
    reg,cds=cases.gff(f'{CD}/{a}.gff.gz'); sq=dict(cases.faa(f'{CD}/{a}.faa.gz')); assert len(cds)==off[gi+1]-off[gi]
    for c,k in zip(cds,R[off[gi]:off[gi+1],5]):
        if k>=0:
            s=sq.get(c[4])
            if s and (k not in best or len(s)>len(best[k])): best[k]=s
tmp=f'{N}/fcase/t_{k_}'; os.makedirs(tmp,exist_ok=True)
open(tmp+'/p.fa','w').write(''.join(f'>{k}\n{s}\n' for k,s in best.items()))
subprocess.run([mm,'easy-cluster',tmp+'/p.fa',tmp+'/c',tmp+'/t','--min-seq-id','0.5','-c','0.5','--cov-mode','0','--threads','1','-v','1'],check=True)
m50=np.arange(nclu); ids={}
for l in open(tmp+'/c_cluster.tsv'): r,m=l.split(); m50[int(m)]=ids.setdefault(r,len(ids))
shutil.rmtree(tmp); P=np.zeros((n,len(ids)),bool); q=cl>=0; P[R[q,0],m50[cl[q]]]=True; f50=P.mean(0)[m50]
CMP=bytes.maketrans(b'ACGTacgt',b'0123'*2); enc=np.full(256,4,np.uint8); enc[list(b'ACGT')]=[0,1,2,3]; enc[list(b'acgt')]=[0,1,2,3]
spec=[(1,8),(1,9),(2,10),(4,12),(3,12)]+[(k,3*k) for k in range(5,10)]+[(k,4*k) for k in range(5,10)]; out=[]
for fn in sorted(glob.glob(N+'/fcase/*.fna.gz')):
    a=os.path.basename(fn)[:-7]
    if a not in asms: continue
    gi=asms.index(a); txt=igzip.open(fn,'rb').read(); S={}
    for x in txt.split(b'>')[1:]: h,s=x.split(b'\n',1); S[h.split()[0].decode()]=enc[np.frombuffer(s.replace(b'\n',b''),np.uint8)]
    x=R[off[gi]:off[gi+1]]; c=cl[off[gi]:off[gi+1]]; reg=[r[0] for r in d['regs'][gi]]
    for nm,f in (('80',d['f']),('50',f50)):
        for lab,sel in (('Core',(c>=0)&(f[np.maximum(c,0)]>=.95)),('Accessory',(c>=0)&(f[np.maximum(c,0)]<.95))):
            T=np.zeros((4,4),np.int64); bp=0
            for r,s,e in x[sel][:,1:4]:
                if r<0: continue
                g=S[reg[r]][s:e]; g=g[g<4]; bp+=len(g); np.add.at(T,(g[:-1],g[1:]),1)
            ex={}
            for k,L in spec:
                if k==1: at,gc=AG.expect(T,1,L,True); ex[(k,L)]=(float(at[0])*bp,float(gc[0])*bp)
                else: ex[(k,L)]=float(AG.expect(T,k,L)[0])*bp
            out.append((case,a,nm,lab,bp,int(sel.sum()),float((T.sum(1)[1]+T.sum(1)[2])/T.sum()),ex))
d['m50']=m50; d['f50']=f50; d['exp']=pd.DataFrame(out,columns='case asm clus cls bp genes gc ex'.split()); d['st']['clusters50']=len(ids); pickle.dump(d,open(f'{N}/scr/acc_{k_}.pkl','wb'),4); print(case,len(ids),len(out),flush=True)
