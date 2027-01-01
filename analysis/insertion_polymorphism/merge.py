# Joins catalogue entries that sit at the same place of a genome (different versions of the element) into loci, and collapses near-identical genomes
import collections,re
RT=re.compile(r'reverse transcript|RNA-directed DNA pol|retron|diversity-generating',re.I)
def uf(n):
    p=list(range(n))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    return p,f
def loci(d):
    S=d['sites']; p,f=uf(len(S))
    for i,s in enumerate(S):
        g=s['rep']; c=s['copy']
        for j,t in enumerate(S):
            if i==j: continue
            r=t['geno'].get(g)
            if r and r['state'] in('occupied','other') and r['ctg']==c['ctg'] and abs(r['pos']-c['a'])<600: p[f(i)]=f(j)
    G=collections.defaultdict(list)
    for i in range(len(S)): G[f(i)].append(i)
    out=[]
    for m in G.values():
        m=sorted(m,key=lambda i:-sum(g['state']=='occupied' for g in S[i]['geno'].values())); st={}
        for a in d['accs']:
            v=[S[i]['geno'][a]['state'] for i in m]
            st[a]='occupied' if 'occupied' in v else 'empty' if 'empty' in v else 'other' if 'other' in v else 'absent'
        out.append(dict(sites=m,state=st,rt=any(RT.search(S[i]['copy']['nu']+' '+S[i]['copy']['nd']) for i in m)))
    return out
def clusters(names,dist,cut=0.0005):
    """single linkage at mash distance <= cut"""
    p,f=uf(len(names)); ix={a:i for i,a in enumerate(names)}
    for (a,b),x in dist.items():
        if x<=cut and a in ix and b in ix: p[f(ix[a])]=f(ix[b])
    return {a:f(i) for a,i in ix.items()}
