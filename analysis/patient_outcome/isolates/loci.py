# every one-base repeat of >=5 bases that lies in a gene of the reference, with flanks
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import gzip,re,pandas as pd,bisect
R=dict(kp='GCF_000240185.1_ASM24018v2',pa='GCF_000006765.1_ASM676v1',ab='GCF_000018445.1_ASM1844v1',ec='GCF_000005845.2_ASM584v2',sa='GCF_000013425.1_ASM1342v1')
for s,n in R.items():
    S={};
    for l in gzip.open(f'{STR_WORK}/outcome/reads/ref/{n}_genomic.fna.gz','rt'):
        if l[0]=='>': k=l[1:].split()[0]; S[k]=[]
        else: S[k].append(l.strip().upper())
    S={k:''.join(v) for k,v in S.items()}; ch=max(S,key=lambda k:len(S[k])); q=S[ch]; G={}; C=[]
    for l in gzip.open(f'{STR_WORK}/outcome/reads/ref/{n}_genomic.gff.gz','rt'):
        f=l.rstrip('\n').split('\t')
        if len(f)<9 or f[0]!=ch: continue
        a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
        if f[2] in('gene','pseudogene'): G[a['ID']]=(a.get('gene') or a.get('locus_tag'),a.get('locus_tag'))
        if f[2]=='CDS': C.append((int(f[3])-1,int(f[4]),f[6],*G.get(a.get('Parent'),(a.get('gene',''),'')),a.get('product','')))
    C.sort(); st=[c[0] for c in C]; o=[]
    for m in re.finditer(r'A{5,}|C{5,}|G{5,}|T{5,}',q):
        a,b=m.span()
        if a<16 or b+10>len(q): continue
        i=bisect.bisect_right(st,a)-1; h=next((C[j] for j in range(i,max(-1,i-4),-1) if C[j][0]<=a and b<=C[j][1]),None)
        if h: L=h[1]-h[0]; pos=(a-h[0])/L if h[2]=='+' else (h[1]-b)/L; o.append((a+1,q[a-16:a],m[0][0],q[b:b+10],b-a,h[3],h[4],h[2],round(pos,3),L,h[5]))
    d=pd.DataFrame(o,columns='position left unit right usual_ref gene locus strand place gene_bp product'.split()); k=d.left; d=d[~k.duplicated(keep=False)|True]; print(s,len(d)); d=d[(d.usual_ref>=6)|(d.unit.isin(['G','C']))]; print('  kept',len(d)); d.to_csv(f'{STR_WORK}/outcome/isolates/loci_{s}.csv',index=False); d[['position','left','unit','right']].to_csv(f'{STR_WORK}/outcome/isolates/loci_{s}.tsv',sep='\t',header=False,index=False)
    for t in ('adeN','acrR','mexB','pirA','mucA','ramR','mexR','nfxB','mexZ','ompK35','ompK36','marR','agrC','agrA','acrB','mgrB'): 
        x=d[d.gene==t]; 
        if len(x): print('   ',t,x[['position','unit','usual_ref','place']].values.tolist())
