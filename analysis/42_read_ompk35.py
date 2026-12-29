"""Read ompK35 and ompK36 in every K. pneumoniae assembly with recorded susceptibility (Fig. 8b,c, Supplementary Table 5, Supplementary Data 19)

A complete program: python 42_read_ompk35.py WORK_FOLDER [number of assemblies, for a trial]
It downloads the isolate table and clusters of NCBI Pathogen Detection (PDG000000012.2621, about 0.2 GB) and 2,186 assemblies (12 GB, not kept), and writes
isolates.csv.gz and distances.npz, the inputs of script 43. Copies of both are in data/ompk35. It takes about an hour and can be restarted.
It needs mappy (minimap2) and Biopython.
"""
import sys,os,io,zipfile,subprocess,time,re,pickle
import numpy as np,pandas as pd,mappy
from concurrent.futures import ProcessPoolExecutor
from Bio.Seq import Seq
W=sys.argv[1] if len(sys.argv)>1 else 'ompk35_work'; os.makedirs(W,exist_ok=True); V='PDG000000012.2621'; U=f'https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/{V}/'
def fa(txt):
    out={}
    for b in txt.split('>')[1:]:
        h,_,s=b.partition('\n'); out[h.split()[0]]=s.replace('\n','').upper()
    return out
def load_ref():
    R={}; rc=lambda s:str(Seq(s).reverse_complement()); G={}
    for a in ('GCA_000240185.2','GCA_000016305.1','GCA_000417465.1'):   # HS11286, MGH 78578, and an isolate with intact ompK35: positions of the genes, flanks of ompK36, intact ompK35
        f=f'{W}/{a}.fna'
        if not os.path.exists(f): open(f,'w').write(fetch([a])[0][1])
        G[a]=fa(open(f).read())
    hs=max(G['GCA_000240185.2'].values(),key=len); mg=max(G['GCA_000016305.1'].values(),key=len); up=G['GCA_000417465.1']; F=500
    k36,k35=rc(hs[3727882-1:3728985]),rc(hs[1904308-1:1905386])
    # ompK35 is frameshifted in both finished reference strains, so it is taken from an isolate in which it is intact
    for n,q,g in (('ompK35',k35,up),('ompK36',k36,{'c':mg})):
        fn=f'{W}/ref_{n}_{os.getpid()}.fna'; open(fn,'w').write(''.join(f'>{k}\n{v}\n' for k,v in g.items())); h=max(mappy.Aligner(fn,preset='asm10').map(q),key=lambda h:h.mlen); sq=g[h.ctg]; os.remove(fn)
        reg=sq[max(0,h.r_st-900):h.r_en+900]; reg=rc(reg) if h.strand<0 else reg
        orf=max((m[0] for fr in range(3) for m in re.finditer(r'ATG(?:...)*?(?:TAA|TAG|TGA)',reg[fr:])),key=len); i=reg.find(orf); assert i>=F and len(reg)-i-len(orf)>=F
        R[n]=(reg[i-F:i+len(orf)+F],F,F+len(orf))
    return R
REF=None
def aa(s): 
    s=s[:len(s)//3*3]; return str(Seq(s).translate())
def gene(al,ctg,ref,s,e):
    """status, observed ORF nt sequence, note"""
    hs=[h for h in al.map(ref) if h.mlen/max(h.blen,1)>.88 and h.q_en-h.q_st>60 and h.mapq>=0]
    hs=[h for h in hs if min(h.q_en,e)-max(h.q_st,s)>40 or h.q_en<=s or h.q_st>=e]
    g=[h for h in hs if min(h.q_en,e)-max(h.q_st,s)>40]
    if not g:
        return ('absent_flanks' if len(hs)>1 else 'not_found'),'',''
    h=max(g,key=lambda h:min(h.q_en,e)-max(h.q_st,s))
    seq=ctg[h.ctg]
    if h.q_st<=s and h.q_en>=e:
        reg=seq[h.r_st:h.r_en]; reg=str(Seq(reg).reverse_complement()) if h.strand<0 else reg
        # locate start by walking the cigar in query orientation
        q,r=h.q_st,0; cig=h.cigar if h.strand>0 else h.cigar[::-1]
        pos={}
        for n,op in cig:
            if op in(0,7,8):
                if q<=s<q+n: pos['s']=r+s-q
                if q<=e-1<q+n: pos['e']=r+e-q
                q+=n;r+=n
            elif op==1:
                if q<=s<q+n: pos['s']=r
                q+=n
            elif op in(2,3): r+=n
        if 's' not in pos: return 'start_lost','',''
        o=reg[pos['s']:]; 
        if 'e' in pos: full=reg[pos['s']:pos['e']]
        else: full=o
        # largest single gap in the target (insertion such as IS within one alignment)
        big=max([n for n,op in cig if op==2]+[0])
        p=aa(o).split('*')[0]; L=(e-s)//3-1
        if o[:3] not in('ATG','GTG','TTG'): st='start_lost'
        elif big>=200: st='insertion'
        elif len(p)>=.95*L: st='intact'
        else: st='truncated'
        return st,full if len(full)<4000 else full[:4000],f'{len(p)}/{L}'
    # gene broken in the alignment: contig edge or insertion/deletion inside a contig
    edge=lambda h,side:(h.r_st<100 if (side=='l')==(h.strand>0) else h.ctg_len-h.r_en<100)
    miss=[]
    if h.q_st>s+3: miss.append('edge' if edge(h,'l') else 'inside')
    if h.q_en<e-3: miss.append('edge' if edge(h,'r') else 'inside')
    if not miss:   # ends within three bases of the gene
        return 'near_full','',''
    q0=max(h.q_st,s)
    return ('interrupted' if 'inside' in miss else 'contig_edge'),'',f'{h.q_st-s}:{h.q_en-s}'
code=np.full(256,255,np.uint8)
for i,c in enumerate(b'ACGT'): code[c]=i
def sketch(ctgs,k=21,scale=200):
    out=[]
    for s in ctgs.values():
        a=code[np.frombuffer(s.encode(),np.uint8)]
        if len(a)<k: continue
        n=len(a)-k+1; f=np.zeros(n,np.uint64); r=np.zeros(n,np.uint64); bad=np.zeros(n,bool)
        b=a.astype(np.uint64)&np.uint64(3)
        for i in range(k):
            f=(f<<np.uint64(2))|b[i:i+n]; r|=(np.uint64(3)-b[i:i+n])<<np.uint64(2*i)
        cs=np.concatenate([[0],np.cumsum(a>3)]); bad=(cs[k:]-cs[:-k])>0
        m=np.minimum(f,r)[~bad]
        h=m*np.uint64(0x9E3779B97F4A7C15); h^=h>>np.uint64(32); h*=np.uint64(0xD6E8FEB86659FD93); h^=h>>np.uint64(29)
        out.append(h[h<np.uint64((1<<64)//scale)])
    return np.unique(np.concatenate(out)) if out else np.array([],np.uint64)
def one(a):
    acc,txt=a; global REF
    if REF is None: REF=load_ref()
    c=fa(txt); tmp=f'{W}/tmp_{os.getpid()}.fa'
    open(tmp,'w').write(''.join(f'>{k}\n{v}\n' for k,v in c.items()))
    al=mappy.Aligner(tmp,preset='asm10',best_n=20); res=[acc,sum(map(len,c.values())),len(c)]
    for n in('ompK35','ompK36'): res+=list(gene(al,c,*REF[n]))
    os.remove(tmp); return res,sketch(c)
def fetch(accs):
    u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+'%2C'.join(accs)+'/download?include_annotation_type=GENOME_FASTA'
    for t in range(5):
        p=subprocess.run(['curl','-sf','-m','300',u],capture_output=True)
        try:
            z=zipfile.ZipFile(io.BytesIO(p.stdout)); return [(n.split('/')[2],z.read(n).decode()) for n in z.namelist() if n.endswith('.fna')]
        except Exception as x: time.sleep(5*(t+1))
    return []

# ---- isolates: resistance, carbapenemases and porin mutations as recorded at NCBI
def cls(s):
    c=set()
    for x in s.split(','):
        if '=' in x and x.split('=')[1] in('PARTIAL','PARTIAL_END_OF_CONTIG','MISTRANSLATION','HMM'): 
            if 'END' not in x: continue
        n=x.split('=')[0]
        if n.startswith('blaKPC'): c.add('KPC')
        elif n.startswith('blaNDM'): c.add('NDM')
        elif re.match(r'blaOXA-(48|162|163|181|204|232|244|245|247|370|405|436|438|439|484|505|517|519|538|546|547|566|567|731|788|793|833|894|918|920|922|923|924|929|930|933|934)$',n): c.add('OXA-48-like')
        elif re.match(r'bla(VIM|IMP|IMI|NMC|SME|GES)-',n): c.add('other')
    return c

def table(name,url):
    f=f'{W}/{name}'
    if not os.path.exists(f): subprocess.run(['curl','-sf','-o',f+'.part',U+url],check=True); os.rename(f+'.part',f)
    return f
def isolates():
    d=pd.read_csv(table('metadata.tsv',f'AMR/{V}.amr.metadata.tsv'),sep='\t',dtype=str,low_memory=False).rename(columns={'#label':'label'})
    d=d[d.AST_phenotypes.notna()&(d.AST_phenotypes!='NULL')&d.scientific_name.str.startswith('Klebsiella pneumoniae',na=False)&d.asm_acc.notna()&(d.asm_acc!='NULL')].drop_duplicates('asm_acc').set_index('asm_acc')
    c=pd.read_csv(table('clusters.tsv',f'Clusters/{V}.reference_target.cluster_list.tsv'),sep='\t',dtype=str); g=d.AMR_genotypes.fillna(''); o=pd.DataFrame(index=d.index.rename('assembly'))
    o['biosample'],o['project'],o['cluster'],o['collection_date'],o['country']=d.biosample_acc,d.bioproject_acc,d.target_acc.map(dict(zip(c.target_acc,c.PDS_acc))),d.collection_date,d.geo_loc_name
    o['carbapenemase']=g.map(cls).map(lambda c:'none' if not c else 'several' if len(c)>1 else next(iter(c)))
    o['OmpK35_truncated_AMRFinderPlus']=g.str.contains(r'ompK35_[A-Z]\d+\w*?(?:fsTer\d+|Ter\d*)=POINT'); o['duplication_AMRFinderPlus']=g.str.contains(r'ompK36_(?:D135DGD|T136TDT|D135DD)=POINT')
    o['porin_mutations_AMRFinderPlus']=g.str.findall(r'(ompK3[56]_[^=,]+)=POINT').str.join(' ')
    for k in ('meropenem','imipenem','cefepime','ceftazidime','trimethoprim-sulfamethoxazole','amikacin','gentamicin'):   # 1 resistant or non-susceptible, 0 susceptible or intermediate
        x=d.AST_phenotypes.str.extract('(?:^|,)'+re.escape(k)+'=([^,]+)')[0]; o[k.replace('-','_')]=x.map({'R':1,'NS':1,'S':0,'I':0,'SDD':0}).astype('Int64')
    return o
# ---- state of each porin
def state35(r):
    if r.ompK35_gene=='intact': return 'lost' if r.OmpK35_truncated_AMRFinderPlus and int(r.ompK35_residues_or_span.split('/')[0])<342 else 'intact'
    if r.ompK35_gene in ('truncated','interrupted','absent_flanks'): return 'lost'
    if r.ompK35_gene=='start_lost': return 'lost' if r.ompK35_residues_or_span and int(r.ompK35_residues_or_span.split('/')[0])<100 else 'unclear'
    return 'unclear'
def state36(r):
    if r.ompK36_gene=='intact' or (r.ompK36_gene=='truncated' and int(r.ompK36_residues_or_span.split('/')[0])>=.9*367): return 'full length'
    return 'unclear' if r.ompK36_gene=='contig_edge' else 'lost'
def loop3(q):
    m=re.search(r'PEF(.{2,12}?)Y',aa(q)) if q else None; return m[1] if m else None
if __name__=='__main__':
    o=isolates(); accs=sorted(o.index)[:int(sys.argv[2]) if len(sys.argv)>2 else None]; print(len(o),'isolates with an assembly and recorded susceptibility; reading',len(accs),flush=True)
    load_ref(); P=W+'/read.pkl'; done=pickle.load(open(P,'rb')) if os.path.exists(P) else {}; todo=[a for a in accs if a not in done]
    with ProcessPoolExecutor(4) as ex:
        for i in range(0,len(todo),40):
            for r,s in ex.map(one,fetch(todo[i:i+40])): done[r[0]]=(r,s)
            pickle.dump(done,open(P,'wb')); print(len(done),'read',flush=True); time.sleep(.4)
    t=pd.DataFrame([done[a][0] for a in accs if a in done],columns='assembly assembly_size contigs ompK35_gene q35 ompK35_residues_or_span ompK36_gene q36 ompK36_residues_or_span'.split()).set_index('assembly'); o=t.join(o)
    o['OmpK35'],o['OmpK36'],o['ompK36_loop3_residues']=o.apply(state35,axis=1),o.apply(state36,axis=1),o.q36.map(loop3); o['duplication']=o.duplication_AMRFinderPlus|o.ompK36_loop3_residues.isin(['GGDGDT','GGDTDT','GGDDT'])
    # distance between two assemblies from the share of 21-mers in common (one in 200 sampled), as in Mash
    import scipy.sparse as sp
    S=[done[a][1] for a in o.index]; u,k=np.unique(np.concatenate(S),return_inverse=True); M=sp.csr_matrix((np.ones(len(k),np.float32),k,np.cumsum([0]+[len(s) for s in S])),shape=(len(S),len(u))); I=(M@M.T).toarray(); n=np.diag(I); J=I/(n[:,None]+n[None]-I); D=np.where(J>0,-np.log(np.where(J>0,2*J/(1+J),1))/21,1.)
    np.savez_compressed(W+'/distances.npz',assembly=np.array(list(o.index)),upper=D[np.triu_indices(len(S),1)].astype(np.float32)); o.drop(columns=['q35','q36']).to_csv(W+'/isolates.csv.gz'); print(pd.crosstab(o.OmpK35,o.duplication).to_string())
