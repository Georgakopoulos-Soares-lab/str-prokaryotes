import gzip,re,bisect,pandas as pd,os
GR={l.split()[0]:l.split()[1:] for l in open('groups.txt')}
def L(s,g):
    S={}
    for l in gzip.open(f'ref/{s}.fna.gz','rt'):
        if l[0]=='>': k=l[1:].split()[0]; S[k]=[]
        else: S[k].append(l.strip().upper())
    S={k:''.join(v) for k,v in S.items()}; C={}; N={}
    for l in gzip.open(f'ref/{s}.gff.gz','rt'):
        f=l.rstrip('\n').split('\t')
        if len(f)<9: continue
        a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
        if f[2] in('gene','pseudogene'): N[a['ID']]=a.get('gene') or a.get('locus_tag')
        if f[2]=='CDS': C.setdefault(f[0],[]).append((int(f[3])-1,int(f[4]),f[6],N.get(a.get('Parent'),''),a.get('product',''),a.get('locus_tag','')))
    a1,g1=(6,5) if g=='inf' else (7,6); rx=[(1,re.compile('A{%d,}|T{%d,}|G{%d,}|C{%d,}'%(a1,a1,g1,g1)))]+[(u,re.compile(r'([ACGT]{%d})\1{%d,}'%(u,(3 if u<5 else 2)))) for u in range(2,10)]
    o=[]
    for ch,q in S.items():
        c=sorted(C.get(ch,[])); st=[x[0] for x in c]; seen=[]
        for u,r in rx:
            for m in r.finditer(q):
                a,b=m.span()
                if a<16 or b+10>len(q): continue
                un=q[a:a+u]
                if any(u%k==0 and un==un[:k]*(u//k) for k in range(1,u)): continue
                e=b
                if u>1:
                    # trailing partial copy belongs to right flank
                    pass
                if 'N' in q[a-16:b+10]: continue
                i=bisect.bisect_right(st,a)-1; h=next((c[j] for j in range(i,max(-1,i-4),-1) if c[j][0]<=a and b<=c[j][1]),None)
                if h: w=('gene',h[3],h[4],h[2],round(((a-h[0]) if h[2]=='+' else (h[1]-b))/(h[1]-h[0]),3),h[5])
                else:
                    n=c[i+1] if i+1<len(c) else None; p=c[i] if i>=0 else None; w=('intergenic','','','','','')
                    if n and n[2]=='+' and n[0]-b<200: w=('upstream',n[3],n[4],'+',n[0]-b,n[5])
                    elif p and p[2]=='-' and a-p[1]<200: w=('upstream',p[3],p[4],'-',a-p[1],p[5])
                o.append((s,ch,a+1,q[a-16:a],un,q[b:b+10],(b-a)//u,*w))
    return pd.DataFrame(o,columns='species contig pos left unit right ref where gene product strand place locus'.split())
for g,v in GR.items():
    d=pd.concat([L(s,g) for s in v if os.path.exists(f'ref/{s}.gff.gz')]); 
    # a repeat whose flanks occur twice cannot be placed
    d=d[~d.duplicated(['left','unit','right'],keep=False)].reset_index(drop=True)
    d.to_csv(f'{g}.csv',index=False); d.assign(n=d.index)[['n','left','unit','right']].to_csv(f'{g}.tsv',sep='\t',header=False,index=False); print(g,len(d)); print(d.groupby('species').size().to_dict()); print(d.unit.str.len().value_counts().to_dict())
