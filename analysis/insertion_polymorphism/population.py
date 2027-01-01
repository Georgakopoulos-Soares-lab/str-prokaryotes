# Joins assemblies and reads: strain lineages, occupancy per locus, smallest number of changes on the strain tree
import os,re,glob,pickle,subprocess,collections,sys
import numpy as np,pandas as pd
import merge,calls,trees
CUT=0.001
def loadsr(W):
    o={}; err={}
    for D_ in ('sr','sr_redo'):
        for f in glob.glob(W+f'/{D_}/*.pk'):
            try: x=pickle.load(open(f,'rb'))
            except Exception: continue
            if x.get('err'): err[x['acc']]=x['err'][:40]; continue
            if any('alt' not in y for y in x['sites']): continue
            x['dir']=D_; o[x['acc']]=x
    return o,err
nm=lambda x: re.sub(r'\.(fa|msh|fq)$','',x.split('/')[-1]) if x.split('/')[-1]!='x.fq' else x.split('/')[-2].replace('r_','')
def dists(W,sp,runs,SR):
    fs=[f"{W}/{SR[a]['dir']}/{a}.msh" for a in runs]; fs=[f for f in fs if os.path.exists(f)]
    asm=W+'/catalogue/'+sp.replace(' ','_').replace('/','_')+'.msh'; tmp=f'{W}/tmp/all{os.getpid()}.msh'
    if os.path.exists(tmp): os.remove(tmp)
    subprocess.run(['mash','paste',tmp,asm]+fs,capture_output=True); t=subprocess.run(['mash','dist',tmp,tmp],capture_output=True,text=True).stdout
    return {(nm(p[0]),nm(p[1])):float(p[2]) for p in (l.split('\t') for l in t.split('\n') if l)}
def species(a):
    W,sp,d,runs,SR,bs=a
    if 'loci' not in d: d['loci']=merge.loci(d)
    D=dists(W,sp,runs,SR); A=[x for x in d['accs'] if (x,x) in D]; ok=[]; rr=[]
    for r in runs:
        m=min([D.get((x,r),1) for x in A] or [1]); st='used' if m<=0.05 else 'not this species (Mash distance %.3f)'%m
        if (r,r) not in D: st='too few reads'
        rr.append(dict(sp=sp,run=r,mash=m,status=st)); ok+=[r] if st=='used' else []
    names=A+ok; cl=merge.clusters(names,{k:v for k,v in D.items() if k[0]!=k[1]},CUT)
    # same BioSample = same strain
    B=collections.defaultdict(list)
    for x in names: B[bs.get(x,x)].append(x)
    for v in B.values():
        for x in v[1:]:
            o,n=cl[x],cl[v[0]]
            if o!=n: cl={k:(n if c==o else c) for k,c in cl.items()}
    C={r:[calls.locus_call(d,l,SR[r]['sites']) for l in d['loci']] for r in ok}
    G=collections.defaultdict(list)
    for x in names: G[cl[x]].append(x)
    G=list(G.values()); rep=[next((x for x in g if x in A),g[0]) for g in G]; M=np.array([[D[(a_,b_)] if a_!=b_ else 0 for b_ in rep] for a_ in rep]); M=(M+M.T)/2; tr=None
    if len(rep)>=4:
        lab,adj=trees.nj(rep,M); tr=trees.rooted(lab,adj)
    out=[]; det=[]
    for k,l in enumerate(d['loci']):
        S=[]; src=[]
        for g in G:
            ra=[C[x][k][0] for x in g if x in C]; aa=[l['state'][x] for x in g if x in A]; v=[x for x in ra+aa if x in('occupied','empty')]
            h=set(v); S.append(None if not h or len(h)>1 else 1 if 'occupied' in h else 0); src.append((len([x for x in ra if x in('occupied','empty')])>0,len([x for x in aa if x in('occupied','empty')])>0,'both' in ra or len(h)>1))
        no=sum(s==1 for s in S); ne=sum(s==0 for s in S); s0=d['sites'][l['sites'][0]]['copy']
        R1=[(s,i) for i,(s,z) in enumerate(zip(S,src)) if s is not None and z[0]]
        o=dict(sp=sp,locus=k,rt=l['rt'],entries=len(l['sites']),acc=d['sites'][l['sites'][0]]['rep'],locus_tag=s0['lt'],left_gene=s0['nu'],right_gene=s0['nd'],n_lineages=len(G),occupied=no,empty=ne,reads_occupied=sum(s==1 for s,_ in R1),reads_empty=sum(s==0 for s,_ in R1),mixed=sum(z[2] for z in src),
               med_occ=np.median([C[r][k][1] for r in ok if C[r][k][0]=='occupied'] or [np.nan]),med_emp=np.median([C[r][k][2] for r in ok if C[r][k][0]=='empty'] or [np.nan]))
        if no and ne:
            i1=[i for i,s in enumerate(S) if s==1]; i0=[i for i,s in enumerate(S) if s==0]; o['closest_pair']=float(M[np.ix_(i1,i0)].min()); o['max_dist']=float(M.max())
            if tr is not None and no+ne>=4:
                o['changes'],o['gains_min'],o['gains_max']=trees.changes(tr[0],tr[1],{i:s for i,s in enumerate(S)})
        out.append(o); det+=[dict(sp=sp,locus=k,strain=r,lineage=cl[r],source='reads' if r in C else 'assembly',call=C[r][k][0] if r in C else l['state'][r],reads_both_edges=C[r][k][1] if r in C else None,reads_empty_site=C[r][k][2] if r in C else None) for r in names]
    return rr,out,det,(rep,M,G)
