"""map one public run: maprun.py asm run maxspots PAIRED|SINGLE [adapter] -> .cache/frag/{asm}.{run}.npz
stores unique (MAPQ>=10) fragments: contig index, start, end, strand of read 1, length of read 1 after trimming"""
import sys,os,subprocess,re,json,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import rnalib as R,numpy as np,pysam
a,run,mx,lay=sys.argv[1:5]; ad=sys.argv[5] if len(sys.argv)>5 else ''
th=os.environ.get('TH','1'); out=f'{R.C}/frag/{a}.{run}.npz'; os.makedirs(R.C+'/frag',exist_ok=True); os.makedirs(R.C+'/idx',exist_ok=True); os.makedirs(R.C+'/sra',exist_ok=True)
if os.path.exists(out) or run in open(R.C+'/skip.txt').read().split(): sys.exit()
fast='--very-fast' if mx=='3000000' else ''
mx='400000' if mx=='3000000' else mx
if ad=='polyA': mx,fast=('12000000' if run.startswith('SRR2492') else '5000000'),'--very-fast'
elif mx!='400000': mx,fast=('12000000' if lay=='SINGLE' else '4000000'),'--very-fast'
def genome():
    p=f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{a[4:7]}/{a[7:10]}/{a[10:13]}'
    if all(os.path.exists(f'{R.G}/{a}.{x}') and os.path.getsize(f'{R.G}/{a}.{x}')>1000 for x in('genomic.fna','genomic.gff')): return
    for k in range(4):
        h=subprocess.run(['curl','-s','-m','30',p+'/'],capture_output=True,text=True).stdout; m=re.search(a+r'_[^/"]*',h)
        if m: break
        time.sleep(2)
    d=m.group(0)
    for x in('genomic.fna','genomic.gff'):
        subprocess.run(f"curl -sf --retry 5 --retry-all-errors -m 90 -o {R.G}/{a}.{x}.gz.{run} {p}/{d}/{d}_{x}.gz && gunzip -c {R.G}/{a}.{x}.gz.{run} > {R.G}/{a}.{x}.{run} && mv {R.G}/{a}.{x}.{run} {R.G}/{a}.{x}; rm -f {R.G}/{a}.{x}.gz.{run}",shell=True,check=True)
genome(); idx=f'{R.C}/idx/m_{a}'
if not os.path.exists(idx+'.ok'):
    # keep one copy of each rRNA gene, so that rRNA reads map once and fast
    S={k:bytearray(v,'ascii') for k,v in R.fasta(a).items()}; seen=set()
    for q in R.genes(a).query("kind=='rRNA'").itertuples():
        if q.product in seen: S[q.seq][q.start:q.end]=b'N'*(q.end-q.start)
        seen.add(q.product)
    t=f'{idx}.{run}'; open(t+'.fa','w').write(''.join(f'>{k}\n{v.decode()}\n' for k,v in S.items()))
    subprocess.run(f'bowtie2-build -q {t}.fa {t} && for s in 1 2 3 4 rev.1 rev.2; do mv {t}.$s.bt2 {idx}.$s.bt2; done; rm {t}.fa; touch {idx}.ok',shell=True,check=True)
sra=f'{R.C}/sra/{run}'
subprocess.run(['curl','-sf','--retry','4','--retry-all-errors','-m','900','-o',sra,f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'],check=True)
pe=lay=='PAIRED'
poly=ad=='polyA'
if poly: ad=''
pt="cutadapt -a 'A{100};min_overlap=8;e=0.1' -m 16 - 2>/dev/null |" if poly else ''
cmd=f"fastq-dump -X {mx} --skip-technical --split-spot -Z {sra} 2>/dev/null | {pt} fastp --stdin --stdout -w 1 -Q {'--interleaved_in' if pe else ''} {'-a '+ad if ad else ''} -l 16 -j {sra}.json -h /dev/null 2>/dev/null | bowtie2 {fast} -p {th} -x {idx} {'--interleaved - -X 1000 --no-mixed --no-discordant' if pe else '-U -'} --no-unal 2>{sra}.log"
if pe: cmd=cmd[:cmd.index('|')]+f"| minimap2 -ax sr --frag=yes -F 1000 -t {th} {R.G}/{a}.genomic.fna - 2>/dev/null"
nr=nm=0
P=subprocess.Popen(['bash','-o','pipefail','-c',cmd],stdout=subprocess.PIPE)
F=pysam.AlignmentFile(P.stdout,'r'); ref=list(F.references); rows=[]
for r in F:
    if pe:
        if r.is_secondary or r.is_supplementary or not r.is_read1: continue
        nr+=1; nm+=not r.is_unmapped
        if not r.is_proper_pair: continue
    if r.mapping_quality<10 or (pe and not r.is_read1) : continue
    if pe:
        t=r.template_length; s=min(r.reference_start,r.next_reference_start); e=s+abs(t)
    else: s=r.reference_start;e=r.reference_end
    rows.append((r.reference_id,s,e,r.is_reverse,r.query_length))
if P.wait(): sys.exit('pipeline failed '+run)
if pe: open(sra+'.log','w').write(f'{nr} reads; of these:\n{100*nm/max(nr,1):.2f}% overall alignment rate\n')
if not rows and not os.path.getsize(sra+'.log')==0 and open(sra+'.log').read().startswith('0 reads'): print('NOREADS',run,a,flush=True); os.rename(sra,sra+'.csra'); sys.exit()
M=np.array(rows,dtype=np.int32).reshape(-1,5); lg=open(sra+'.log').read()
m=re.search(r'([\d.]+)% overall',lg); n=re.search(r'(\d+) reads',lg)
np.savez_compressed(out,c=M[:,0].astype(np.int16),s=M[:,1],e=M[:,2],r=M[:,3].astype(bool),l=M[:,4].astype(np.int16),ref=np.array(ref),info=np.array(json.dumps(dict(run=run,asm=a,reads=int(n.group(1)) if n else 0,overall=float(m.group(1)) if m else -1,pe=pe))))
os.remove(sra); print(run,a,len(M),m and m.group(1),flush=True)
