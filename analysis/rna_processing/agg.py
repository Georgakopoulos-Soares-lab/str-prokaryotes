"""breadth: family copies against matched control genes of the same run"""
import glob,os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,numpy as np,pandas as pd
def met(o,skip=()):
    F=o['F'];F=F[F.same].copy(); rows=[]
    for t in F.itertuples():
        a,b=o['prof'][t.tag,'a'],o['prof'][t.tag,'b']; z=400
        def side(p,g,first):
            if g<0: return dict(fl=np.nan,dip=np.nan,p5=np.nan,p3=np.nan)
            # first: gap lies upstream of anchor (a) else downstream (b)
            lo,hi=(z-g,z) if first else (z,z+g); fl=np.r_[p[0,max(0,lo-150):max(0,lo-50)],p[0,hi+50:min(801,hi+150)]].mean(); w=slice(max(0,lo-10),min(801,hi+10))
            e=p[1:, max(0,lo-200):min(801,hi+200)].mean(1)
            return dict(fl=fl,dip=p[0,w].min()/fl if fl>0 else np.nan,p5=p[1,w].max()/e[0] if e[0]>0 else np.nan,p3=p[2,w].max()/e[1] if e[1]>0 else np.nan)
        u=side(a,t.gapU,True);d=side(b,t.gapD,False); rows.append(dict(tag=t.tag,**{k+'U':v for k,v in u.items()},**{k+'D':v for k,v in d.items()}))
    F=F.merge(pd.DataFrame(rows,columns=['tag','flU','dipU','p5U','p3U','flD','dipD','p5D','p3D']),on='tag'); F['rel']=np.log2((F.tpmX+1)/np.sqrt((F.tpmU+1)*(F.tpmD+1))); F['du']=np.log2((F.tpmD+1)/(F.tpmU+1)); return F
def match(F,k=5):
    c=F[~F.fam&(F.nU+F.nD>=30)];f=F[F.fam&(F.nU+F.nD>=30)]; out=[]
    if len(c)<k: return f.assign(set=range(len(f))),c.iloc[:0]
    v=lambda x:np.c_[np.log(x.gapU),np.log(x.gapD),.5*np.log(x.tpmU+1),.5*np.log(x.tpmD+1),np.log(x.end-x.start)]
    f=f[(f.gapU>0)&(f.gapD>0)]; 
    for i,x in zip(f.index,v(f)): out.append(c.iloc[np.argsort(((v(c)-x)**2).sum(1))[:k]].assign(set=f.tag[i]))
    return f.assign(set=f.tag),(pd.concat(out) if out else c.iloc[:0])
if __name__=='__main__':
    fam=[];ctl=[];info=[]
    for p in sorted(glob.glob(R.C+'/feat/*.pkl')):
        o=pd.read_pickle(p); info.append(dict(asm=o['info']['asm'],run=o['info']['run'],pe=o['info']['pe'],reads=o['info']['reads'],overall=o['info']['overall'],n_cds=o['n_cds'],sf=o['sf'],raw=o['raw'],frag=o['frag']))
        F=met(o); f,c=match(F); fam.append(f);ctl.append(c)
    pd.DataFrame(info).to_csv(R.C+'/runinfo.csv',index=False); pd.concat(fam).to_pickle(R.C+'/fam.pkl'); pd.concat(ctl).to_pickle(R.C+'/ctl.pkl'); I=pd.DataFrame(info); print(len(I),I.pe.sum(),I[I.pe][['overall','n_cds','sf','frag']].describe())
