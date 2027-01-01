"""Recent gains and losses of repeat units in eight pathogens: genomes whose repeat length differs from the length shared by at least four
of their five closest relatives. The shared length is taken as ancestral. loss_shift and gain_shift count the changes whose net length is not a multiple of three bases.   python 39_recent_changes.py <clinical folder> -> recent_changes.csv.gz"""
import sys,glob,os,time,numpy as np,pandas as pd
C=sys.argv[1]; E=pd.read_csv(C+'/repeat_events.csv.gz',keep_default_na=False,na_values=['nan','']); ALL=[]
for name in E.species.unique():
    t=time.time(); e=E[E.species==name]
    if name in('N_gonorrhoeae','P_aeruginosa'):
        z=np.load(f'{C}/repeat_lengths_{name}.npz'); L=pd.read_csv(f"{C}/repeats_{'FA1090' if name[2]=='g' else 'PAO1'}.csv.gz"); st=L.s.values; O,NB=z['lengths'],z['neighbors'][:,:5]
        k=L.k.values; u=np.array([np.bincount(c[c<250],minlength=250).argmax() for c in O.T]); ok=(O<250); fr=ok.mean(0); mi=((O!=u)&ok).sum(0)/np.maximum(ok.sum(0),1); m=(fr>.8)&(mi<.01)&(k==1); odd=((O[:,m]!=u[m])&ok[:,m]).sum(1); del ok
    else: z=np.load(f'{C}/all_repeats_{name}.npz'); st=z['start']; O,NB,odd=z['lengths'],z['neighbors'][:,:5],z['unusual']
    good=odd<=15; col=pd.Series(np.arange(len(st)),st)[e.start.values].values; O=O[:,col]; n,m=O.shape; T={}
    opp=np.zeros((m,250),np.int32); lo=opp.copy(); ga=opp.copy(); ls=opp.copy(); gs=opp.copy(); J=np.arange(m)
    for a in np.flatnonzero(good).reshape(-1) if False else np.array_split(np.flatnonzero(good),max(good.sum()//400,1)):
        W=np.sort(O[NB[a]],1); c1=W[:,0]==W[:,3]; c2=W[:,1]==W[:,4]; cons=np.where(c1,W[:,0],W[:,1]); v=O[a]; q=(c1|c2)&(cons<250)&(v<250); i,j=np.nonzero(q); c=cons[i,j]; x=v[i,j]
        np.add.at(opp,(j,c),1); w=x<c; np.add.at(lo,(j[w],c[w]),1); w=x>c; np.add.at(ga,(j[w],c[w]),1); fs=(x.astype(int)-c.astype(int))%3!=0; w=(x<c)&fs; np.add.at(ls,(j[w],c[w]),1); w=(x>c)&fs; np.add.at(gs,(j[w],c[w]),1)
    j,l=np.nonzero(opp); r=pd.DataFrame(dict(species=name,start=e.start.values[j],length=l,opp=opp[j,l],loss=lo[j,l],gain=ga[j,l],loss_shift=ls[j,l],gain_shift=gs[j,l])); r=r.merge(e[['start','k','unit','gene','tag','product','rel']],on='start'); r['units']=r.length/r.k; ALL.append(r); print(name,'genomes',int(good.sum()),'losses',r.loss.sum(),'gains',r.gain.sum(),'in genes',r[r.tag.notna()][['loss','gain']].sum().tolist(),round(time.time()-t),flush=True)
pd.concat(ALL).to_csv(C+'/recent_changes.csv.gz',index=False)
