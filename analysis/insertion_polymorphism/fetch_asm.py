# downloads RefSeq sequence and annotation, keeps the sequence and every TIGR02436 copy with 1 kb on both sides
import sys,os,gzip,json,shutil,zipfile,urllib.request,time,re,pickle
from multiprocessing import Pool
W=sys.argv[1]; P=1000; rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def batch(b):
    b=[x for x in b if not os.path.exists(f'{W}/asm/{x[0]}.pk')]
    if not b: return 0
    z=f'{W}/tmp/{b[0][0]}.zip'; body=json.dumps(dict(accessions=[x[0] for x in b],include_annotation_type=['GENOME_FASTA','GENOME_GFF'])).encode()
    for k in range(8):
        try:
            r=urllib.request.urlopen(urllib.request.Request('https://api.ncbi.nlm.nih.gov/datasets/v2/genome/download',data=body,headers={'Content-Type':'application/json'}),timeout=300)
            with open(z,'wb') as o: shutil.copyfileobj(r,o,1<<20)
            zf=zipfile.ZipFile(z); break
        except Exception as e: print('retry',repr(e)[:80],flush=True); time.sleep(10*2**k)
    else: return 0
    N=zf.namelist(); n=0
    for acc,sp,_ in b:
        fa=[x for x in N if f'/{acc}/' in x and x.endswith('.fna')]; gf=[x for x in N if f'/{acc}/' in x and x.endswith('.gff')]
        if not fa or not gf: print('nofile',acc,flush=True); continue
        parse(acc,sp,zf.read(fa[0]).decode(),zf.read(gf[0]).decode()); n+=1
    os.remove(z); return n
def parse(acc,sp,fa,gf):
    f=f'{W}/asm/{acc}'
    S={}; 
    for x in fa.split('>')[1:]: h,s=x.split('\n',1); S[h.split()[0]]=s.replace('\n','').upper()
    g={}
    for ln in gf.split('\n'):
        c=ln.split('\t')
        if len(c)==9 and c[2]=='CDS':
            at=dict(q.split('=',1) for q in c[8].split(';') if '=' in q); g.setdefault(c[0],{})[at.get('locus_tag',at.get('ID'))]=(int(c[3])-1,int(c[4]),c[6],at.get('product',''),at.get('protein_id',''),'pseudo' in at)
    out=[]
    for ctg,d in g.items():
        v=sorted((a,b,s,p,pid,ps,lt) for lt,(a,b,s,p,pid,ps) in d.items())
        for i,x in enumerate(v):
            if x[3]!='four helix bundle protein': continue
            a,b,s=x[:3]; w=S[ctg][max(0,a-P):b+P]; o=a-max(0,a-P); r=len(w)-o-(b-a); up=v[i-1] if i else None; dn=v[i+1] if i+1<len(v) else None
            gu=a-up[1] if up else None; gd=dn[0]-b if dn else None; nu,nd=(up[3] if up else ''),(dn[3] if dn else ''); so=(up is not None and dn is not None and up[2]==s==dn[2])
            if s=='-': w=rc(w); o,r=r,o; gu,gd,nu,nd=gd,gu,nd,nu
            out.append(dict(acc=acc,sp=sp,ctg=ctg,lt=x[6],pid=x[4],pseudo=x[5],a=a,b=b,s=s,win=w,gs=o,ge=o+(b-a),gu=gu,gd=gd,nu=nu,nd=nd,same=so,clen=len(S[ctg])))
    with gzip.open(f+'.fa.gz','wt',compresslevel=1) as h: h.write(''.join(f'>{k}\n{v}\n' for k,v in S.items()))
    pickle.dump(out,open(f+'.tmp','wb')); os.replace(f+'.tmp',f+'.pk'); 
if __name__=='__main__':
    os.makedirs(W+'/tmp',exist_ok=True)
    T=[l.rstrip('\n').split('\t') for l in open(W+'/asm_list.tsv')][1:]; T=[(t[0],t[1],0) for t in T]; T.sort(key=lambda t:t[1]); J=[T[i:i+40] for i in range(0,len(T),40)]; n=0
    with Pool(int(sys.argv[2])) as p:
        for i,x in enumerate(p.imap_unordered(batch,J)): n+=x; print(i,len(J),n,round(time.time()),flush=True)
    print('DONE',n,len(T),flush=True)
