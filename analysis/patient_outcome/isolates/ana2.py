import sys,numpy as np,pandas as pd,os,pickle; sp=sys.argv[1]; C=pd.read_csv('/work/outcome/isolates/coh_asm.csv'); C=C[(C.sp==sp)&C.death.notna()]; C=C[[os.path.exists(f'/work/outcome/isolates/ascan/{a}.npz') for a in C.asm]].reset_index(drop=True); A=[];K=[];cc=[0,0,0]
for a,r in zip(C.asm,C.run):
    z=np.load(f'/work/outcome/isolates/ascan/{a}.npz'); n=np.where(z['n']<0,-1,z['n']); A.append(n); K.append(z['k']); f=f'/work/outcome/isolates/scan/{r}.npz'
    if os.path.exists(f):
        c=np.load(f)['counts'].astype(int); s=c.sum(1); m=c.argmax(1); q=(s>=5)&(c.max(1)>=.8*s)&(n>=0); cc[0]+=q.sum(); cc[1]+=(m[q]==n[q]).sum(); u=np.array(pd.read_csv(f'/work/outcome/isolates/loci_{sp}.csv').usual_ref); w=q&(n!=u); cc[2]+=1
A=np.array(A,np.int8); print(sp,'assemblies',len(C),'died',int(C.death.sum()),'called',(A>=0).mean().round(3),'agree with reads: compared, same, genomes',cc); np.savez_compressed(f'/work/outcome/isolates/A_{sp}.npz',A=A); C.to_pickle(f'/work/outcome/isolates/C_{sp}.pkl'); pickle.dump(K,open(f'/work/outcome/isolates/K_{sp}.pkl','wb'))
