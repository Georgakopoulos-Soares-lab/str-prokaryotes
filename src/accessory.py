
import sys,os,pickle,collections,numpy as np,pandas as pd,subprocess,glob
N=sys.argv[1]; case=sys.argv[2]; sys.path.insert(0,N+'/src'); import caselib as CL
k_=case.replace(' ','_'); d=pickle.load(open(f'{N}/case/out_{k_}.pk','rb')); a=pickle.load(open(f'{N}/case/an_{k_}.pk','rb')); T=a['T']; R=d['R'].copy(); n=len(d['asms']); cl=R[:,5].copy(); 
# order genes along each contig, then give a pseudogene the cluster that most often lies between the same two neighbors
o=np.lexsort((R[:,2],R[:,1],R[:,0])); c=cl[o]; same=lambda i,j:(R[o[i],0]==R[o[j],0])&(R[o[i],1]==R[o[j],1]); m=len(o); between=collections.defaultdict(collections.Counter)
i=np.arange(1,m-1); ok=same(i-1,i)&same(i,i+1)&(c[i-1]>=0)&(c[i+1]>=0)&(c[i]>=0)
for x,y,z in zip(c[i[ok]-1],c[i[ok]],c[i[ok]+1]): between[(min(x,z),max(x,z))][y]+=1
i2=i[same(i-1,i)&same(i,i+1)&(c[i-1]>=0)&(c[i+1]>=0)&(c[i]<0)]; res=0
for j in i2:
    q=between.get((min(c[j-1],c[j+1]),max(c[j-1],c[j+1])))
    if q:
        y,ct=q.most_common(1)[0]
        if ct>=2 or n<30: cl[o[j]]=y; res+=1
P0=np.zeros((n,d['nclu']),bool); q=R[:,5]>=0; P0[R[q,0],R[q,5]]=True; P=np.zeros((n,d['nclu']),bool); q=cl>=0; P[R[q,0],cl[q]]=True; f0=P0.mean(0); f=P.mean(0)
T=T.reset_index(drop=True); T['cl2']=np.where(T.g>=0,cl[np.maximum(T.g.values,0)],-1); st=dict(case=case,n=n,clusters=int(d['nclu']),pseudo=int((R[:,5]<0).sum()),placed=res,genes=len(R)); print(st,flush=True)
out=dict(st=st,f=f,f0=f0,cl=cl,R=R,T=T[['gi','acc','st','ln','k','cp','unit','c','g','cl2','key']],L=a['L'],asms=d['asms'],cname=[d['cname'].get(k,'') for k in range(d['nclu'])],regs=[[r[:4] for r in x] for x in d['regs']],cls=a['cl'])
pickle.dump(out,open(f'{N}/scr/acc_{k_}.pkl','wb'),protocol=4)
