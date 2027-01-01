import numpy as np,pandas as pd
rng=np.random.default_rng(1)
for sp,tags in (('kp',['KPHS_51470','KPHS_25490','KPHS_45330','KPHS_52420']),('sa',['SAOUHSC_00377'])):
    C=pd.read_pickle(f'C2_{sp}.pkl'); A=np.load(f'A2_{sp}.npz')['A']; L=pd.read_csv(f'loci_{sp}.csv'); D=np.load(f'D_{sp}.npz')['D']; R=pd.read_csv(f'res_{sp}.csv')
    for t in tags:
        r=R[R.tag==t].sort_values('pc' if t!='KPHS_45330' else 'p').iloc[0]; v=A[:,r.locus]; q=v>=0; x=(v<r.usual) if r.change=='shorter' else (v>r.usual) if r.change=='longer' else (v!=r.usual); q&=x|(v==r.usual); x=x&q
        print('\n',t,r['product'],r.unit,r.usual,r.change,'p clone',r.pc,'place',r.place); print(C[x].groupby(['project','clone','source','date']).death.agg(['size','sum']).to_string()[:1400])
        st=(C.project+'_'+C.clone.astype(str)).values; y=C.death.values.astype(int); s=[g for g in pd.unique(st[x]) if y[(st==g)&q].std()>0 and (~x[(st==g)&q]).any()]; w=q&np.isin(st,s); obs=y[w&x].sum(); P=np.zeros(20000)
        for g in s: 
            i=np.nonzero(w&(st==g))[0]; k=x[i].sum(); yy=y[i]; P+=np.array([rng.permutation(yy)[:k].sum() for _ in range(20000)])
        print('informative clones',[(g,int((w&(st==g)&x).sum()),int(y[w&(st==g)&x].sum()),int((w&(st==g)&~x).sum()),int(y[w&(st==g)&~x].sum())) for g in s],'obs',obs,'exp',P.mean().round(2),'perm p',2*min((P<=obs).mean(),(P>=obs).mean())); d=D[np.ix_(x,x)]; print('distance among carriers',np.median(d).round(5),'max',d.max().round(4))
