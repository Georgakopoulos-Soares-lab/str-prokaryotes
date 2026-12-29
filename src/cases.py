# case studies: parses annotations of many strains per species, clusters proteins, matches repeat tracts between strains
import sys,os,re,glob,pickle,collections,subprocess,numpy as np
from isal import igzip
from urllib.parse import unquote
ga=lambda s,k: (lambda m:m.group(1) if m else '')(re.search('(?:^|;)'+k+'=([^;\n]*)',s))
def gff(fn):
    reg=[];cds=[];seen={}
    for l in igzip.open(fn,'rb').read().decode('latin1').split('\n'):
        if not l or l[0]=='#': continue
        f=l.split('\t')
        if len(f)<9: continue
        if f[2]=='region' and ('genome=' in f[8] or 'mol_type' in f[8]): reg.append((f[0],int(f[4]),'Is_circular=true' in f[8],ga(f[8],'genome')))
        elif f[2]=='CDS':
            i=ga(f[8],'ID'); 
            if i in seen: c=cds[seen[i]]; c[1]=min(c[1],int(f[3])-1); c[2]=max(c[2],int(f[4])) if abs(int(f[4])-c[2])<20000 else c[2]; continue
            seen[i]=len(cds); hm=re.search(r'HMM:([A-Z]+\d+)|(WP_\d+)',f[8]); cds.append([f[0],int(f[3])-1,int(f[4]),f[6],ga(f[8],'protein_id'),unquote(ga(f[8],'product')),ga(f[8],'gene'),'pseudo=true' in f[8],ga(f[8],'locus_tag'),unquote(ga(f[8],'Note'))[:80]])
    return reg,cds
def faa(fn):
    for q in igzip.open(fn,'rb').read().decode('latin1').split('>')[1:]:
        h,s=q.split('\n',1); yield h.split()[0],s.replace('\n','')
def rc12(x):  # reverse complement of 12-mers packed in 24 bits
    x=np.asarray(x,np.uint64); y=np.zeros_like(x)
    for i in range(12): y=(y<<np.uint64(2))|(np.uint64(3)-((x>>np.uint64(2*i))&np.uint64(3)))
    return y
def locus_key(k,up,dn):  # inner 12 bp on both sides, strand independent
    a=np.asarray(up,np.uint64)&np.uint64((1<<24)-1); b=np.asarray(dn,np.uint64)>>np.uint64(24); a2,b2=rc12(b),rc12(a)
    v=(a<<np.uint64(24))|b; w=(a2<<np.uint64(24))|b2; return (np.minimum(v,w)<<np.uint64(4))|np.asarray(k,np.uint64), v>w
def run_case(case,asms,CD,mm,tmp,out):
    """returns genes per strain (cluster ids) and writes proteins; asms in order"""
    os.makedirs(tmp,exist_ok=True); prod=collections.defaultdict(collections.Counter); seqs={}; G=[]
    for gi,a in enumerate(asms):
        reg,cds=gff(f'{CD}/{a}.gff.gz'); G.append((reg,cds))
        for w,s in faa(f'{CD}/{a}.faa.gz'): seqs.setdefault(w,s)
    with open(tmp+'/p.fa','w') as f:
        for w,s in seqs.items(): f.write(f'>{w}\n{s}\n')
    subprocess.run([mm,'easy-cluster',tmp+'/p.fa',tmp+'/c',tmp+'/t','--min-seq-id','0.8','-c','0.8','--cov-mode','0','--threads','2','-v','1'],check=True)
    cl={}; ids={}
    for l in open(tmp+'/c_cluster.tsv'):
        r,m=l.rstrip('\n').split('\t'); cl[m]=ids.setdefault(r,len(ids))
    name=collections.defaultdict(collections.Counter); gene=collections.defaultdict(collections.Counter)
    rows=[]
    for gi,(reg,cds) in enumerate(G):
        ri={r[0]:i for i,r in enumerate(reg)}
        for c in cds:
            k=cl.get(c[4],-1)
            if k>=0: name[k][c[5]]+=1; 
            if k>=0 and c[6]: gene[k][c[6]]+=1
            rows.append((gi,ri.get(c[0],-1),c[1],c[2],c[3]=='+',k,c[7]))
    wid={w:i for i,w in enumerate(seqs)}; pid=[wid.get(c[4],-1) for reg,cds in G for c in cds]; prod=[c[5] for reg,cds in G for c in cds]; gsym=[c[6] for reg,cds in G for c in cds]; note=[c[9] for reg,cds in G for c in cds]
    pickle.dump(dict(case=case,asms=list(asms),regs=[g[0] for g in G],R=np.array(rows,np.int32),pid=np.array(pid,np.int32),prod=np.array(prod),gsym=np.array(gsym),note=np.array(note),cname={k:v.most_common(1)[0][0] for k,v in name.items()},cgene={k:v.most_common(1)[0][0] for k,v in gene.items()},nclu=len(ids)),open(out,'wb'),4)
    return len(seqs),len(ids)
if __name__=='__main__':
    import pandas as pd,time,shutil
    CD,mm=sys.argv[1:3]; CS=pd.read_pickle(CD+'/CS.pkl')
    while True:
        left=0
        for case,g in CS.groupby('case',sort=False):
            out=f"{CD}/out_{case.replace(' ','_')}.pk"
            if os.path.exists(out): continue
            if not all(os.path.exists(f'{CD}/{a}.gff.gz') and os.path.exists(f'{CD}/{a}.faa.gz') for a in g.asm): left+=1; continue
            t0=time.time(); tmp=CD+'/tmp'; shutil.rmtree(tmp,ignore_errors=True); print(case,len(g),run_case(case,g.asm.tolist(),CD,mm,tmp,out),round(time.time()-t0),flush=True)
        if not left: break
        time.sleep(15)
    print('DONE',flush=True)
