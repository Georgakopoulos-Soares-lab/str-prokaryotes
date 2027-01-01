# state of every PAO1 gene in each assembly: python scan.py accessions.txt workers
import sys,os,re,gzip,subprocess,urllib.request,time,numpy as np
from multiprocessing import Pool
W=os.environ.get('WORKDIR','.').rstrip('/')+'/'; MM=os.environ.get('MINIMAP2','minimap2'); STOP={'TAA','TAG','TGA'}; T=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(T)[::-1]
G=[]
for r in open(W+'pao1_cds_from_genomic.fna').read().split('>')[1:]:
    h,s=r.split('\n',1); s=s.replace('\n','').upper(); t=re.search(r'\[locus_tag=(.*?)\]',h)[1]
    if len(s)>=240 and len(s)%3==0 and 'pseudo=true' not in h: G.append((t,(re.search(r'\[gene=(.*?)\]',h) or [0,''])[1],s))
IX={g[0]:i for i,g in enumerate(G)}
if not os.path.exists(W+'genes.fa'): open(W+'genes.fa','w').write(''.join(f'>{t}\n{s}\n' for t,_,s in G))
def get(u,k=4):
    for i in range(k):
        try: return urllib.request.urlopen(u,timeout=60).read()
        except Exception as e:
            err=e; time.sleep(1+2*i)
    raise err
CS=re.compile(r'(:\d+|\*[a-z]{2}|[+-][a-z]+)')
def one(a):
    OUTF=f'{W}st/{a}.npz'
    if os.path.exists(OUTF): return 0
    try:
        d=f'https://ftp.ncbi.nlm.nih.gov/genomes/all/{a[:3]}/{a[4:7]}/{a[7:10]}/{a[10:13]}/'; n=re.search(rf'href="({a}_[^"/]*)/"',get(d).decode())[1]
        f=gzip.decompress(get(f'{d}{n}/{n}_genomic.fna.gz')); S={}
        for r in f.decode().split('>')[1:]: h,s=r.split('\n',1); S[h.split()[0]]=s.replace('\n','').upper()
        p=subprocess.run([MM,'-cx','asm20','--cs','-w','25','--secondary=no','-t','1','/dev/stdin',W+'genes.fa'],input=f,capture_output=True).stdout.decode()
    except Exception as e: return f'{a} {e}'
    st=np.zeros(len(G),'u1'); pos=np.zeros(len(G),'i2'); ln=np.zeros(len(G),'i1'); H={}
    for l in p.split('\n'):
        if l: l=l.split('\t'); H.setdefault(l[0],[]).append(l)
    # 0 not found, 1 intact, 2 frameshift, 3 stop, 4 interrupted within a contig, 5 at a contig end
    for t,L in H.items():
        i=IX[t]; g=G[i][2]; q=max(L,key=lambda l:int(l[9])); n=len(g); a0,b0,ts,te,tl=int(q[2]),int(q[3]),int(q[7]),int(q[8]),int(q[6]); fw=q[4]=='+'
        if a0>30 or b0<n*.9:
            e=(a0>30 and (ts<60 if fw else tl-te<60)) or (b0<n*.9 and (tl-te<60 if fw else ts<60)); st[i]=5 if e else 4; pos[i]=a0 if a0>30 else b0; continue
        s=S[q[5]][ts:te]; s=s if fw else rc(s); cs=next(x for x in q if x.startswith('cs:Z:'))[5:]
        if '+' not in cs and '-' not in cs:
            o=(-a0)%3; k=next((j for j in range(o,len(s)-2,3) if s[j:j+3] in STOP),None)
            if k is None or a0+k>=n*.9: st[i]=1
            else: st[i]=3; pos[i]=a0+k
            continue
        # with indels: walk the alignment; cs is relative to the target strand
        ops=CS.findall(cs); ops=ops if fw else ops[::-1]; qp,tp=a0,0; first=0; ev=[]
        for x in ops:
            if x[0]==':': m=int(x[1:]); qp+=m; tp+=m
            elif x[0]=='*': qp+=1; tp+=1
            elif x[0]=='+': ev.append((qp,tp,-(len(x)-1))); qp+=len(x)-1   # bases in the query (PAO1) only: deletion
            else: ev.append((qp,tp,len(x)-1)); tp+=len(x)-1
        o=(-a0)%3; k=next((j for j in range(o,len(s)-2,3) if s[j:j+3] in STOP),None)
        if k is None: st[i]=1 if sum(e[2] for e in ev)%3==0 else 2; pos[i]=0 if st[i]==1 else ev[-1][0]; continue
        pre=[e for e in ev if e[1]<=k]; net=sum(e[2] for e in pre); qk=a0+k-net
        if qk>=n*.9: st[i]=1; continue
        if net%3:
            c=0
            for e in pre:
                if c%3==0 and e[2]%3: first=e
                c+=e[2]
            st[i]=2; pos[i]=first[0]; ln[i]=max(-100,min(100,first[2]))
        else: st[i]=3; pos[i]=qk
    np.savez_compressed(OUTF,st=st,pos=pos,ln=ln); return 0
if __name__=='__main__':
    os.makedirs(W+'st',exist_ok=True); A=open(sys.argv[1]).read().split(); t=time.time()
    with Pool(int(sys.argv[2])) as p:
        for k,r in enumerate(p.imap_unordered(one,A,chunksize=4)):
            if r: print(r,flush=True)
            if k%200==199: print(k+1,round(time.time()-t),flush=True)
    print('DONE')
