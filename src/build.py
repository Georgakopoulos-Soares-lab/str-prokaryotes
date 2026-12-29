import numpy as np,pandas as pd,glob,os
def replicons(N):
    """one row per finished replicon, with STR counts, simulated counts and histograms"""
    rows=[];Hs=[];Ho=[];SH=[];SO=[];seen=set()
    for f in sorted(glob.glob(N+'/bulk/*.npz')):
        if 'tmp' in f: continue
        z=np.load(f)
        if 'hdr' not in z.files: continue
        h=z['hdr']; acc=np.array([x.split(' ',1)[0] for x in h]); k=np.array([a not in seen for a in acc]); seen.update(acc); i=np.flatnonzero(k); hist=z['hist'][i]; sh=z['shist'][i]; ho=z['homo'][i]; so=z['shomo'][i]
        d=pd.DataFrame(dict(vol=os.path.basename(f)[:-4],i=i,acc=acc[i],title=[x.split(' ',1)[1] if ' ' in x else '' for x in h[i]],len=z['len'][i],acgt=z['acgt'][i],gc=z['gc'][i],cov=np.ravel(z['cov'])[i],scov=np.ravel(z['scov'])[i]))
        n=z['n'][i]; sn=z['sn'][i]
        for u in range(1,10): d[f'n{u}']=n[:,u]; d[f's{u}']=sn[:,u]
        rows.append(d); Hs.append(hist); Ho.append(ho); SH.append(sh); SO.append(so)
    return pd.concat(rows,ignore_index=True),np.concatenate(Hs),np.concatenate(Ho),np.concatenate(SH),np.concatenate(SO)
