# Cyanobacterium aponinum: finds every copy of the element in Nanopore reads, without using the catalogue, and places the sequence
# on both sides of each copy in a finished genome. Both sides must fall at one place, on one molecule.
import sys,os,pickle,subprocess,collections,gzip
import pysam
W,acc,spots,ref=sys.argv[1:5]; d=f'{W}/tmp/n_{acc}'; os.makedirs(d,exist_ok=True); F=600
sh=lambda c:subprocess.run(c,shell=True,capture_output=True,text=True)
if not os.path.exists(f'{W}/ap_{acc}.fa'):
    sh(f'curl -sf -o {d}/x.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}'); sh(f'cd {d} && fastq-dump --fasta 0 -X {spots} -M 2000 --split-spot --skip-technical -Z ./x.sra > {W}/ap_{acc}.fa'); os.remove(f'{d}/x.sra')
sh(f'gunzip -c {W}/asm/{ref}.fa.gz > {d}/ref.fa')
sh(f'minimap2 -t 1 -c -x map-ont -k 13 -w 5 {W}/ap_element.fa {W}/ap_{acc}.fa > {d}/e.paf')
H=collections.defaultdict(list)
for l in open(f'{d}/e.paf'):
    c=l.split('\t'); 
    if int(c[8])-int(c[7])>=0.8*int(c[6]) and int(c[9])/int(c[10])>.8: H[c[0]].append((int(c[2]),int(c[3]),c[4],int(c[9])))
S={}; k=None
for l in open(f'{W}/ap_{acc}.fa'):
    if l[0]=='>': k=l[1:].split()[0]
    elif k in H: S[k]=S.get(k,'')+l.strip()
n=0
with open(d+'/fl.fa','w') as o:
    for r,v in H.items():
        v.sort(key=lambda x:-x[3]); kept=[]
        for x in v:
            if all(x[1]<y[0]+50 or x[0]>y[1]-50 for y in kept): kept.append(x)
        for a,b,st,_ in kept:
            if a<F+20 or len(S[r])-b<F+20: continue
            o.write(f'>{n}_L\n{S[r][a-F:a]}\n>{n}_R\n{S[r][b:b+F]}\n'); n+=1
sh(f'minimap2 -t 1 -a -x map-ont --secondary=no {d}/ref.fa {d}/fl.fa > {d}/f.sam'); P={}
for r in pysam.AlignmentFile(f'{d}/f.sam'):
    if r.is_unmapped or r.is_supplementary or r.mapping_quality<20: continue
    P[r.query_name]=(r.reference_name,'-' if r.is_reverse else '+',(r.reference_end if r.query_name.endswith('L')!=r.is_reverse else r.reference_start))
pl=[]
for i in range(n):
    a,b=P.get(f'{i}_L'),P.get(f'{i}_R')
    if a and b and a[0]==b[0] and a[1]==b[1] and abs(a[2]-b[2])<2500: pl.append((a[0],(a[2]+b[2])//2,abs(a[2]-b[2])))
pl.sort(); G=[]
for x in pl:
    if G and G[-1][-1][0]==x[0] and x[1]-G[-1][-1][1]<400: G[-1].append(x)
    else: G.append([x])
out=[(g[0][0],sorted(x[1] for x in g)[len(g)//2],len(g),sorted(x[2] for x in g)[len(g)//2]) for g in G]
pickle.dump(dict(acc=acc,ref=ref,copies=n,placed=len(pl),sites=out),open(f'{W}/ap_{acc}.pk','wb')); print(acc,n,len(pl),len([x for x in out if x[2]>=3]),flush=True)
