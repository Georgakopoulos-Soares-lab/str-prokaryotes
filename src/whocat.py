
# stream the WHO mutation catalogue repository and keep phenotypes and non-synonymous, non-silent genotype rows
import sys,tarfile,urllib.request,os,time,io,gzip,re
AM=sys.argv[1]; O=AM+'/who'; os.makedirs(O,exist_ok=True); t0=time.time(); tot=0; keep=0
r=urllib.request.urlopen('https://codeload.github.com/GTB-tbsequencing/mutation-catalogue-2023/tar.gz/refs/heads/main',timeout=120)
tf=tarfile.open(fileobj=r,mode='r|gz'); idx=open(O+'/index.tsv','w')
for m in tf:
    if not m.isfile(): continue
    tot+=m.size; idx.write(f'{m.size}\t{m.name}\n'); idx.flush(); n=m.name.split('/',1)[1]
    if '/phenotype' in n or 'full_genotypes' in n or n.endswith('.xlsx'):
        f=tf.extractfile(m); q=O+'/'+re.sub(r'[^A-Za-z0-9._-]+','_',n)[-150:]
        if 'full_genotypes' in n:
            with gzip.open(q+'.gz','wt',compresslevel=4) as g:
                hd=f.readline().decode(); g.write(hd)
                for l in f:
                    if b'synonymous_variant' in l: continue
                    g.write(l.decode())
        elif m.size<2e8: open(q,'wb').write(f.read())
    print(round(time.time()-t0),round(tot/1e6),n[-110:],flush=True)
print('DONE',flush=True)
