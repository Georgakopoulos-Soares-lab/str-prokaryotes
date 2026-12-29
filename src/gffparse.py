import sys,os,re,pickle,time,glob
from isal import igzip
from urllib.parse import unquote
IN=sys.argv[1]; OUT=sys.argv[2]; os.makedirs(OUT,exist_ok=True)
ga=lambda s,k: (lambda m:m.group(1) if m else '')(re.search('(?:^|;)'+k+'=([^;\n]*)',s))
def parse(fn):
    t=igzip.open(fn,'rb').read().decode('latin1'); reg=[]; cds=[]; seen=set(); rna=0
    for l in t.split('\n'):
        if not l or l[0]=='#': continue
        f=l.split('\t')
        if len(f)<9: continue
        y=f[2]
        if y=='region' and 'ID=' in f[8] and ('genome=' in f[8] or 'mol_type' in f[8]): reg.append((f[0],int(f[4]),'Is_circular=true' in f[8],ga(f[8],'genome'),ga(f[8],'plasmid-name')))
        elif y=='CDS':
            a=f[8]; i=ga(a,'ID'); p=unquote(ga(a,'product')) if 'product=' in a else ''; g=ga(a,'gene'); go=ga(a,'Ontology_term'); ps='pseudo=true' in a
            if i in seen: cds.append((f[0],int(f[3]),int(f[4]),f[6],None,None,None,ps)); continue
            seen.add(i); hm=re.search(r'HMM:([A-Z]+\d+)',a); cds.append((f[0],int(f[3]),int(f[4]),f[6],p,g,(go,hm.group(1) if hm else ''),ps))
        elif y=='rRNA' and '16S' in f[8]: rna+=1
    return reg,cds,rna
if __name__=='__main__':
    while True:
        fs=[f for f in glob.glob(IN+'/*.gff.gz') if not os.path.exists(OUT+'/'+os.path.basename(f)[:-7]+'.pk')]; w=[]
        for f in fs:
            try: r=parse(f)
            except Exception as e: print(f,repr(e)[:100],flush=True); continue
            a=os.path.basename(f)[:-7]
            pickle.dump(r,open(OUT+'/'+a+'.tmp','wb'),4); os.replace(OUT+'/'+a+'.tmp',OUT+'/'+a+'.pk')
        print(len(os.listdir(OUT)),flush=True)
        if os.path.exists(IN+'/STOP') and not fs: break
        time.sleep(20)
