# Element ends in short reads that continue into sequence other than the known neighbor: places both flanks in the assemblies of the species
# (the ISMapper idea). A new location needs a left and a right flank, each in at least 3 reads, that fall within 200 bp of each other,
# in the right order, at least 2 kb from the catalogued locus.
import sys,gzip,pickle,collections
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def places(W,sp,d,runs,SR,used):
    Q=collections.defaultdict(list)
    for r in runs:
        if r not in used: continue
        for k,l in enumerate(d['loci']):
            if l['rt']: continue
            for i in l['sites']:
                L=[c[1] for t in SR[r]['sites'][i]['foreign'] if t[0][0]=='L' for c in t[2]]; R=[c[1] for t in SR[r]['sites'][i]['foreign'] if t[0][0]=='R' for c in t[2]]
                if L and R: Q[(r,k)].append((L,R))
    if not Q: return []
    G={}
    for a in d['accs']:
        for x in gzip.open(f'{W}/asm/{a}.fa.gz','rt').read().split('>')[1:]: h,s=x.split('\n',1); G[(a,h)]=s.strip()
    def find(q):
        o=[]
        for (a,h),s in G.items():
            for st,t in (('+',q),('-',rc(q))):
                i=s.find(t); n=0
                while i>=0 and n<4: o.append((a,h,st,i,i+len(t))); i=s.find(t,i+1); n+=1
        return o
    out=[]
    for (r,k),v in Q.items():
        best=None
        for L,R in v:
            fl=[x for q in {l[-25:] for l in L} for x in find(q)]; fr=[x for q in {z[:25] for z in R} for x in find(q)]
            for a in fl:
                for b in fr:
                    if a[:3]!=b[:3]: continue
                    gap=(b[3]-a[4]) if a[2]=='+' else (a[3]-b[4])
                    if not -30<=gap<=200: continue
                    pos=(a[4]+b[3])//2; same=False
                    for i in d['loci'][k]['sites']:
                        g=d['sites'][i]['geno'][a[0]]
                        if g.get('ctg')==a[1] and abs(g['pos']-pos)<2000: same=True
                    c=(same,abs(gap)); 
                    if best is None or c<best[0]: best=(c,a[0],a[1],pos,gap)
        if best: out.append(dict(sp=sp,run=r,locus=k,same_place=best[0][0],acc=best[1],ctg=best[2],pos=best[3],gap=best[4]))
    return out
