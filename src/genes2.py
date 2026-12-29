import numpy as np,pandas as pd,pickle,os,glob,collections
def panel_loci(N,rep):  # rep: DataFrame vol,i,asm,acc for panel replicons -> dict acc -> structured array
    D={}
    for v,g in rep.groupby('vol'):
        z=np.load(f'{N}/bulk/{v}.npz'); r=z['h_rec']; o=np.argsort(r,kind='stable'); rs=r[o]; st=z['h_start'][o]; ln=z['h_len'][o]; k=z['h_k'][o]; u=z['h_unit'][o]
        a=np.searchsorted(rs,g.i.values); b=np.searchsorted(rs,g.i.values,'right')
        for acc,x,y in zip(g.acc.values,a,b): D[acc]=(st[x:y],ln[x:y],k[x:y],u[x:y])
    return D
def build(N,panel,LOC,log=print,fam=None,go=None,n0=0,cls=None,nbr=None):
    CL=(lambda L:(L[2]%3!=0,L[2]%3==0)) if cls is None else cls
    fam={} if fam is None else fam;go={} if go is None else go; G=[];FA=[];GO=[];pos=np.zeros((2,20),np.int64); reg_=[]
    for gi,a in enumerate(panel):
        f=f'{N}/gp/{a}.pk'
        if not os.path.exists(f): continue
        reg,cds,rna=pickle.load(open(f,'rb')); by=collections.defaultdict(list); fc={};gc={}
        for r in reg: reg_.append((a,)+r)
        tot=dict(asm=a,cod=0,ncds=0,rna16=rna,loc_c_s=0,loc_c_i=0,loc_n_s=0,loc_n_i=0,bp=sum(r[1] for r in reg),seqs=0)
        for c in cds: by[c[0]].append(c)
        for r in reg:
            sid=r[0]; L=by.get(sid,[]); loc=LOC.get(sid)
            if loc is not None: tot['seqs']+=1
            if not L: 
                if loc is not None: s,s2=CL(loc); tot['loc_n_s']+=int(s.sum()); tot['loc_n_i']+=int(s2.sum())
                continue
            S=np.array([c[1]-1 for c in L]); E=np.array([c[2] for c in L]); o=np.argsort(S,kind='stable'); S=S[o];E=E[o]; ns=np.zeros(len(L),int); ni=np.zeros(len(L),int)
            if loc is not None and len(loc[0]):
                s0=loc[0]; e0=s0+loc[1]; j=np.searchsorted(S,s0,'right')-1; hit=np.full(len(s0),-1)
                for d in (0,1): 
                    jj=j-d; ok=(jj>=0)&(hit<0); q=np.where(ok,jj,0); ok&=(E[q]>=e0); hit[ok]=q[ok]
                sh,si=CL(loc); inn=hit>=0; np.add.at(ns,hit[inn&sh],1); np.add.at(ni,hit[inn&si],1); tot['loc_n_s']+=int((~inn&sh).sum()); tot['loc_n_i']+=int((~inn&si).sum()); tot['loc_c_s']+=int((inn&sh).sum()); tot['loc_c_i']+=int((inn&si).sum())
                if nbr is not None:
                    ar=np.flatnonzero((loc[2]>=5)&(loc[1]>=4*loc[2]))
                    for x in ar:
                        jx=int(np.searchsorted(S,s0[x],'right')-1)
                        if inn[x]: nbr.append((n0+len(G),1,L[o[hit[x]]][4] or '',0,int(loc[2][x])))
                        else:
                            for q_,d_ in ((jx,s0[x]-E[jx] if jx>=0 else 10**9),(jx+1,S[jx+1]-e0[x] if jx+1<len(S) else 10**9)):
                                if 0<=q_<len(S) and d_<=300: nbr.append((n0+len(G),0,L[o[q_]][4] or '',int(d_),int(loc[2][x])))
                h=hit[inn]; mid=s0[inn]+loc[1][inn]/2; st=np.array([L[x][3]=='+' for x in o])[h] if len(h) else np.zeros(0,bool); rel=(mid-S[h])/(E[h]-S[h]) if len(h) else np.zeros(0); rel=np.where(st,rel,1-rel); b=np.clip((rel*20).astype(int),0,19); np.add.at(pos[0],b[sh[inn]],1); np.add.at(pos[1],b[si[inn]],1)
            for x,oi in enumerate(o):
                c=L[oi]; bp=c[2]-c[1]+1; tot['cod']+=bp; tot['ncds']+=1; p=c[4]
                if p is None: continue
                q=fam.setdefault(p,len(fam)); t=fc.get(q)
                if t is None: fc[q]=[1,bp,ns[x],ni[x]]
                else: t[0]+=1;t[1]+=bp;t[2]+=ns[x];t[3]+=ni[x]
                g=c[6][0]
                if g:
                    for w in g.split(','):
                        q=go.setdefault(w[3:],len(go)); t=gc.get(q)
                        if t is None: gc[q]=[1,bp,ns[x],ni[x]]
                        else: t[0]+=1;t[1]+=bp;t[2]+=ns[x];t[3]+=ni[x]
        G.append(tot); n=n0+len(G)-1
        FA.append(np.column_stack([np.full(len(fc),n),np.fromiter(fc.keys(),int),np.array(list(fc.values()),int).reshape(-1,4)]).astype(np.int32)); GO.append(np.column_stack([np.full(len(gc),n),np.fromiter(gc.keys(),int),np.array(list(gc.values()),int).reshape(-1,4)]).astype(np.int32))
        if n%2000==0: log(n,len(fam),len(go))
    return pd.DataFrame(G),np.concatenate(FA),np.concatenate(GO),fam,go,pos,pd.DataFrame(reg_,columns='asm acc len circular kind plasmid'.split())
