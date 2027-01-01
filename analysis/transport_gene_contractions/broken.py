# state of every gene in the genomes read by scan.py
exec(open('scan.py').read().split('def get')[0])
from load import *
n=len(asm); ngen=len(G); ST=np.zeros((n,ngen),'u1'); PO=np.zeros((n,ngen),'i2'); H=np.zeros(n,bool)
for i,a in enumerate(asm):
    f=f'st/{a}.npz'
    if os.path.exists(f): r=np.load(f); ST[i]=r['st']; PO[i]=r['pos']; H[i]=True
rows=[]
for h in open('pao1_cds_from_genomic.fna'):
    if h[0]=='>': k=lambda x:(re.search(r'\['+x+r'=(.*?)\]',h) or [0,''])[1]; rows.append((k('locus_tag'),k('gene'),k('protein')))
cds=pd.DataFrame(rows,columns='locus_tag gene product'.split()).drop_duplicates('locus_tag').set_index('locus_tag'); tags=[g[0] for g in G]; nm=[g[1] or g[0] for g in G]
LOF=np.isin(ST,[2,3,4]); CALL=np.isin(ST,[1,2,3,4])
