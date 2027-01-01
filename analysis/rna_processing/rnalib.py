"""TIGR02436 loci in reference genomes, read mapping and read-end counts."""
import re,os,ctypes,subprocess,numpy as np,pandas as pd,pysam
H=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(os.path.dirname(H),'.cache'); G=C+'/genomes'
_L=ctypes.CDLL(H+'/hairpin.so')
def ir(u,v):
    o=(ctypes.c_int*6)(); s=_L.ir(u.encode(),len(u),v.encode(),len(v),o); return s,list(o)
RC=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(RC)[::-1]
def fasta(a):
    d={};k=None
    for l in open(f'{G}/{a}.genomic.fna'):
        if l[0]=='>':k=l[1:].split()[0];d[k]=[]
        else:d[k].append(l.strip().upper())
    return {k:re.sub('[^ACGT]','N',''.join(v)) for k,v in d.items()}
def genes(a):
    """one row per gene; start 0-based, end exclusive; kind CDS/rRNA/tRNA/other"""
    g={};K={}
    for l in open(f'{G}/{a}.genomic.gff'):
        if l[0]=='#':continue
        x=l.rstrip('\n').split('\t'); at=dict(p.split('=',1) for p in x[8].split(';') if '=' in p); t=at.get('locus_tag')
        if not t: continue
        if x[2] in('gene','pseudogene'): g.setdefault(t,dict(tag=t,seq=x[0],start=int(x[3])-1,end=int(x[4]),strand=x[6],old=at.get('old_locus_tag',''),name=at.get('gene',''),pseudo=x[2]=='pseudogene' or at.get('pseudo')=='true'))
        elif x[2] in('CDS','rRNA','tRNA','ncRNA','tmRNA','RNase_P_RNA','SRP_RNA','riboswitch'): K[t]=(x[2],at.get('product',''),at.get('protein_id',''))
    d=pd.DataFrame(g.values()); d['kind']=[K.get(t,('other',))[0] for t in d.tag]; d['product']=[K.get(t,('','',''))[1] for t in d.tag]; d['protein']=[K.get(t,('','',''))[2] for t in d.tag]
    return d.sort_values(['seq','start']).reset_index(drop=True)
FAM=re.compile('four helix bundle protein|S23 ribosomal protein',re.I)
def loci(a,which=None):
    """insertions (or all genes in `which`) with neighbours in transcript direction and hairpin arms in genome coordinates"""
    g=genes(a);s=fasta(a);out=[]
    c=g[g.kind.isin(['CDS'])|(g.pseudo)]
    for i in g.index:
        r=g.loc[i]
        if (which is None and not FAM.search(r['product'])) or (which is not None and r.tag not in which): continue
        L=g.loc[i-1] if i>0 and g.seq[i-1]==r.seq else None; R=g.loc[i+1] if i+1<len(g) and g.seq[i+1]==r.seq else None
        S=s[r.seq]; a5=max(0,r.start-150);U=S[a5:r.start];V=S[r.end:r.end+150]
        sc,o=ir(U,V)
        up,dn=(L,R) if r.strand=='+' else (R,L)
        out.append(dict(asm=a,tag=r.tag,seq=r.seq,start=r.start,end=r.end,strand=r.strand,score=sc,pairs=o[4],
          left0=a5+o[0],left1=a5+o[1],right0=r.end+o[2],right1=r.end+o[3],
          up=up.tag if up is not None else '',up_product=up['product'] if up is not None else '',up_strand=up.strand if up is not None else '',up_start=up.start if up is not None else -1,up_end=up.end if up is not None else -1,
          dn=dn.tag if dn is not None else '',dn_product=dn['product'] if dn is not None else '',dn_strand=dn.strand if dn is not None else '',dn_start=dn.start if dn is not None else -1,dn_end=dn.end if dn is not None else -1))
    return pd.DataFrame(out)
