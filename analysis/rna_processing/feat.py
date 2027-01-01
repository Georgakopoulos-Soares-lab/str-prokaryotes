"""per run: features of every family copy and of matched control genes. feat.py -> .cache/feat/{asm}.{run}.pkl"""
import sys,os,glob,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,numpy as np,pandas as pd
os.makedirs(R.C+'/feat',exist_ok=True)
_m={}
def triples(a):
    """family copies and all other middle genes (240-480 bp, both neighbours protein-coding, same strand, gaps 15-250) with inverted-repeat score"""
    if a in _m: return _m[a]
    g=R.genes(a);s=R.fasta(a);g['fam']=g['product'].map(lambda x:bool(R.FAM.search(x)));out=[]
    for i in range(1,len(g)-1):
        L,M,Q=g.iloc[i-1],g.iloc[i],g.iloc[i+1]
        if L.seq!=M.seq or Q.seq!=M.seq or M.kind!='CDS': continue
        same=L.strand==M.strand==Q.strand and L.kind=='CDS' and Q.kind=='CDS'; gl,gr=M.start-L.end,Q.start-M.end
        if not M.fam and not(same and 240<=M.end-M.start<=480 and 15<=gl<=250 and 15<=gr<=250 and not L.fam and not Q.fam): continue
        S=s[M.seq];x=max(0,M.start-150);sc,o=R.ir(S[x:M.start],S[M.end:M.end+150]); U,D=(L,Q) if M.strand=='+' else (Q,L)
        out.append(dict(asm=a,tag=M.tag,fam=M.fam,same=same,seq=M.seq,start=M.start,end=M.end,strand=M.strand,score=sc,pairs=o[4],l0=x+o[0],l1=x+o[1],r0=M.end+o[2],r1=M.end+o[3],
            gapU=gl if M.strand=='+' else gr,gapD=gr if M.strand=='+' else gl,up=U.tag,dn=D.tag,up_product=U['product'],dn_product=D['product'],Us=U.start,Ue=U.end,Ds=D.start,De=D.end))
    _m[a]=(g,pd.DataFrame(out)); return _m[a]
def load(f):
    z=np.load(f,allow_pickle=False); return z,json.loads(str(z['info']))
def orient(z,g):
    """transcript strand of each fragment; returns rev, fraction of reads sense to coding genes"""
    ref=[str(x) for x in z['ref']]; mid=(z['s'].astype(np.int64)+z['e'])//2; rev=z['r']; sen=ant=0
    for k,c in enumerate(ref):
        q=g[(g.seq==c)&(g.kind=='CDS')].sort_values('start')
        if not len(q): continue
        m=np.flatnonzero(z['c']==k); i=np.searchsorted(q.start.values,mid[m],'right')-1; ok=(i>=0)&(mid[m]<q.end.values[np.clip(i,0,None)]); j=i[ok]; same=(q.strand.values[j]=='-')==rev[m][ok]; sen+=same.sum();ant+=(~same).sum()
    f=sen/max(1,sen+ant); return (rev if f>=.5 else ~rev),max(f,1-f),f
def run(f):
    z,info=load(f); a=info['asm']; g,T=triples(a); rev,sf,raw=orient(z,g); st=sf>=.7; ref={str(x):k for k,x in enumerate(z['ref'])}
    D={}
    for c,k in ref.items():
        for sd in '+-':
            m=(z['c']==k)&((rev==(sd=='-')) if st else True); s=z['s'][m];e=z['e'][m]; o=np.argsort(s); D[c,sd]=(s[o],e[o])
    g=g.copy();n=np.zeros(len(g))
    for (c,sd),q in g.groupby(['seq','strand']):
        s,e=D[c,sd] if (c,sd) in D else (np.array([]),)*2
        md=np.sort((s.astype(np.int64)+e)//2) if len(s) else s
        n[q.index]=np.searchsorted(md,q.end.values)-np.searchsorted(md,q.start.values)
    g['na']=0.
    if st:
        for (c,sd),q in g.groupby(['seq','strand']):
            s,e=D[c,'-' if sd=='+' else '+'] if (c,sd) in D else (np.array([]),)*2
            md=np.sort((s.astype(np.int64)+e)//2) if len(s) else s
            g.loc[q.index,'na']=np.searchsorted(md,q.end.values)-np.searchsorted(md,q.start.values)
    g['n']=n; cds=g[(g.kind=='CDS')]; dens=g.n/(g.end-g.start); tot=dens[cds.index].sum(); g['tpm']=dens/max(tot,1e-9)*1e6
    rk=pd.Series(np.nan,index=g.index); rk[cds.index]=g.tpm[cds.index].rank(pct=True); g['pct']=rk; ix=g.set_index('tag'); ix=ix[~ix.index.duplicated()]
    rows=[];prof={}
    for t in T.itertuples():
        if (t.seq,t.strand) not in D: continue
        s,e=D[t.seq,t.strand]; lo,hi=min(t.Us,t.Ds,t.start)-1,max(t.Ue,t.De,t.end)+1
        i,j=np.searchsorted(s,[t.start-1600,t.end+1600]); ss,ee=s[i:j],e[i:j]; fw=t.strand=='+'
        d=dict(asm=a,run=info['run'],tag=t.tag,sf=sf,raw=raw)
        for w,x in(('X',t.tag),('U',t.up),('D',t.dn)): d['n'+w]=ix.n[x];d['tpm'+w]=ix.tpm[x];d['na'+w]=ix.na[x];d['pct'+w]=ix.pct[x]
        # bridging fragments: at least 10 nt in each of the two genes
        def br(p,q): return int(((ss<=p-10)&(ee>=q+10)).sum())
        L=(t.Ue if fw else t.De); Q=(t.Ds if fw else t.Us)
        if t.same:
            bl,bq=br(L,t.start),br(t.end,Q); d['brU'],d['brD']=(bl,bq) if fw else (bq,bl)
        # profile in transcript coordinates, -600..+600 around the ends of the middle gene, physical coverage and ends
        for nm,anc in(('a',t.start if fw else t.end),('b',t.end if fw else t.start)):
            W=np.arange(-400,401); pos=anc+W if fw else anc-1-W
            cov=np.searchsorted(ss,pos,'right')-np.searchsorted(np.sort(ee),pos,'right')
            base=anc-450; k5=np.bincount(np.clip(ss-base,0,900),minlength=901);k3=np.bincount(np.clip(ee-1-base,0,900),minlength=901)
            f5,f3=(k5,k3) if fw else (k3,k5); q=np.clip(pos-base,1,899)
            prof[t.tag,nm]=np.stack([cov,f5[q],f3[q]]).astype(np.int32)
        rows.append(d)
    F=T.merge(pd.DataFrame(rows),on=['asm','tag']); o=dict(F=F,prof=prof,info=info,sf=sf,raw=raw,frag=float(np.median(z['e']-z['s'])) if len(z['s']) else 0,n_cds=float(g.n[cds.index].sum()),genes=g[['tag','n','na','tpm','pct']])
    pd.to_pickle(o,f'{R.C}/feat/'+os.path.basename(f)[:-4]+'.pkl'); return info['run'],a,len(z['s']),round(sf,2),round(raw,2),int(o['n_cds']),int(F.fam.sum()),len(F)
if __name__=='__main__':
    from multiprocessing import Pool
    fs=sys.argv[1:] or sorted(glob.glob(R.C+'/frag/*.npz')); fs=[f for f in fs if not os.path.exists(f'{R.C}/feat/'+os.path.basename(f)[:-4]+'.pkl')]
    with Pool(2) as p:
        for r in p.imap_unordered(run,fs): print(*r,flush=True)
