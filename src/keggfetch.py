# gene-to-KO links (KEGG, under 2 requests per second) and RefSeq annotation (NCBI) of the reference genomes
import sys,os,time,urllib.request,urllib.error,pandas as pd,threading
D=sys.argv[1]; R=pd.read_pickle(D+'/R.pkl'); os.makedirs(D+'/ko',exist_ok=True); os.makedirs(D+'/gff',exist_ok=True)
def get(u,f,wait):
    if os.path.exists(f): return
    for i in range(4):
        try: b=urllib.request.urlopen(u,timeout=90).read(); open(f+'.t','wb').write(b); os.replace(f+'.t',f); break
        except urllib.error.HTTPError as e:
            if e.code in(400,404): break
            time.sleep(10)
        except Exception: time.sleep(10)
    time.sleep(wait)
def a():
    for o in R.index: get('https://rest.kegg.jp/link/ko/'+o,f'{D}/ko/{o}.txt',.5)
def b():
    for g,p in zip(R.gcf,R.ftp): p=p.replace('ftp://','https://').rstrip('/'); get(p+'/'+p.split('/')[-1]+'_genomic.gff.gz',f'{D}/gff/{g}.gff.gz',.35)
t=[threading.Thread(target=x) for x in (a,b)]; [x.start() for x in t]; [x.join() for x in t]; open(D+'/fetch.done','w').write('1')
