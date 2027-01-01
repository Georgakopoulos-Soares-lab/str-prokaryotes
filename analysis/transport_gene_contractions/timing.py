# order of the two lengths within patients
from load import *
C=pd.concat([pd.read_pickle('A.pkl'),pd.read_pickle('B.pkl')]).reset_index(drop=True)
C['date']=pd.to_datetime(C.collection_date.where(C.collection_date.astype(str).str.match(r'^(19|20)\d\d')),format='mixed',errors='coerce',utc=True).dt.tz_localize(None)
C=C.sort_values('set').drop_duplicates('biosample'); C=C[C.pat.notna()&C.date.notna()]; rng=np.random.default_rng(1); out=[]
for n in ('mexB','pirA'):
    obs,null=[],[]
    for p,x in C[C[n].isin([4,5])].groupby('pat'):
        if x.date.nunique()<2 or x[n].nunique()<2: continue
        a,b=x[x[n]==4].date,x[x[n]==5].date; y=x.groupby('date')[n].agg(lambda v:(v==4).mean()); t=(y.index-y.index[0]).days.values.astype(float); t/=t[-1]; f=y.values
        st=lambda f:(f*t).sum(-1)/f.sum(-1)-((1-f)*t).sum(-1)/(1-f).sum(-1)
        s=st(f); obs.append(s); null.append(st(np.array([rng.permutation(f) for _ in range(10000)])))
        out.append((n,p,len(a),len(b),len(t),b.min(),a.min(),b.max(),a.max(),s,'intact first' if b.min()<a.min() else 'same date' if b.min()==a.min() else 'contracted first'))
    m=np.mean(null,0); print(n,len(obs),round(np.mean(obs),3),'p',(1+(m>=np.mean(obs)-1e-12).sum())/10001)
T=pd.DataFrame(out,columns='gene patient n_contracted n_intact dates first_intact first_contracted last_intact last_contracted shift order'.split()); print(T.order.value_counts().to_dict()); T.to_pickle('timing.pkl')
