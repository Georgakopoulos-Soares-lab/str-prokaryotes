# Gene classes and genome size against number and length of STR loci between species (Supplementary Fig. 7)
# Analysis steps in the order they were run. Run 00_setup.py first, in the same Python session.
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md

# ---- Count genes per functional class in the 15,973 annotated new species

import os,sys,glob,pickle,numpy as np
N=STR_WORK+'/.cache/ncbi'; sys.path.insert(0,N+'/src'); import genecls
names=[n for n,_ in genecls.RULES]+['Other named']; ix={n:i for i,n in enumerate(names)}; memo={}; A=[];M=[]
for p in sorted(glob.glob(N+'/gpd/*.pk')):
    v=np.zeros(len(names),np.int32)
    for c in pickle.load(open(p,'rb'))[1]:
        if c[4] is None: continue
        j=memo.get(c[4])
        if j is None: j=memo[c[4]]=ix[genecls.cls(c[4])]
        v[j]+=1
    A.append(os.path.basename(p)[:-3]); M.append(v)
np.savez(N+'/cls_drafts.npz',a=np.array(A),m=np.array(M),names=np.array(names)); print(len(A),np.array(M).mean(0).round(1))


# ---- Relate gene classes to array number and unit number between species, in both sets

t0=time.time()
while not os.path.exists(N+'/cls_drafts.npz') and time.time()-t0<900: time.sleep(5)
time.sleep(1); z=np.load(N+'/cls_drafts.npz'); cN=pd.DataFrame(z['m'],index=z['a'],columns=z['names'])[CLSN]
cF=np.zeros((nG,nC)); np.add.at(cF,(GT[:,0],pc[GT[:,5]]),1); cF=pd.DataFrame(cF,index=panel,columns=CLN)[CLSN]
def multi(tips,y,cc,bp_,gc_):
    X=np.log2(1+cc); X=(X-X.mean(0))/X.std(0); C_=covs(bp_,gc_); r=SL.gls(SL.Tree(list(tips)),y,np.column_stack([X,C_]),list(tips)); s=np.maximum(r['se'],r['cr']); return r['b'][:5],s[:5]
out=[]
for nm,(d,cc,y) in {('Number of arrays','Finished genomes'):(Fa,cF.reindex(Fa.acc).values,np.log2(Fa.arr.values+.5)),('Number of arrays','New species'):(Na,cN.reindex(Na.acc).values,np.log2(Na.arr_c.values+.5)),('Units per array','Finished genomes'):(dF,cF.reindex(dF.acc).values,yy(dF)),('Units per array','New species'):(dN,cN.reindex(dN.acc).values,yy(dN))}.items():
    b,s=multi(d.tip.values,y.astype(float),cc,d.bp.values,d.gcf.values); sd=y.std()
    for p,b1,s1 in zip(CLSN+['Genome size'],b,s): out.append((*nm,p,b1/sd,s1/sd,b1,s1,len(d)))
BS=pd.DataFrame(out,columns='outcome set pred b se raw rawse n'.split()); BS['p']=2*stats.norm.sf(abs(BS.b/BS.se)); print(BS.round(4).to_string()); H2=pd.concat([DONE[c][2] for c in CASES]).groupby(['outcome','case']).h2.first().unstack(0); print(H2.median().round(2).to_dict(),H2.min().round(2).to_dict()); print(len(os.listdir(N+'/win')))


# ---- Test growth temperature against units per array in both sets

tt=AL.drop_duplicates('tip').set_index('tip'); res=[]
for nm,d in (('finished',dF),('new',dN)):
    q=d.assign(y=yy(d),t=tt.tempg.reindex(d.tip).values/10); q=q[np.isfinite(q.t)]; X=np.column_stack([q.t-q.t.mean(),covs(q.bp.values,q.gcf.values)]); r=SL.gls(SL.Tree(list(q.tip)),q.y.values,X,list(q.tip)); s=max(r['se'][0],r['cr'][0]); res.append((nm,len(q),r['b'][0],s,2*stats.norm.sf(abs(r['b'][0]/s)))); print(res[-1])
w=np.array([1/x[3]**2 for x in res]); b=(w*np.array([x[2] for x in res])).sum()/w.sum(); s=w.sum()**-.5; print('combined log2 odds per 10C',b,b-1.96*s,b+1.96*s,2*stats.norm.sf(abs(b/s)))
print(len(os.listdir(N+'/win')),subprocess.run(f'tail -1 {N}/win.log',shell=True,capture_output=True,text=True).stdout)
# how many loci / genes in the summary for the text
print('strains',VT.strains.sum(),'loci',VT.loci.sum(),'variable',VT['var'].sum(),'in genes',VT.var_gene.sum()); print(SW[(SW.switch>=.8)].k.value_counts().to_dict()); sg=SW[SW.switch>=.8]; print('switched loci with majority-off',(sg.on<.5).mean(), 'named',(~sg['prod'].str.contains('hypothetical')).sum())
print(SW[SW.switch>=.8].groupby('case').prod.apply(lambda x: [y for y in x if 'hypothetical' not in y][:12]).to_string()[:100])
for c in ('Xanthomonas oryzae','Yersinia pestis','Burkholderia pseudomallei group'): print(c,[f"{a} [{u}] {o:.2f}" for a,u,o in SW[(SW.case==c)&(SW.switch>=.8)&~SW['prod'].str.contains('hypothetical')][['prod','unit','on']].values][:40])

