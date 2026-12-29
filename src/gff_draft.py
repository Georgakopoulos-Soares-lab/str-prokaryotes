# fetches one annotation file per species at no more than 3 requests per second
import pickle,sys,os,time,json,threading,urllib.request,concurrent.futures as cf
OUT=sys.argv[1]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import gffparse; L=json.load(open(OUT+'/list.json')); RATE=3.0
L=[(a,u) for a,u in L if not os.path.exists(f'{OUT}/{a}.pk')]; t0=time.time(); lock=threading.Lock(); nxt=[t0]; st=[0,0]
def go(x):
    a,u=x
    for k in range(5):
        with lock:
            nxt[0]=max(nxt[0]+1/RATE,time.time()); w=nxt[0]-time.time()
        if w>0: time.sleep(w)
        try:
            with urllib.request.urlopen(u,timeout=60) as r: b=r.read()
            open(f'{OUT}/{a}.tmp','wb').write(b); os.replace(f'{OUT}/{a}.tmp',f'{OUT}/{a}.gff.gz'); q=gffparse.parse(f'{OUT}/{a}.gff.gz'); pickle.dump(q,open(f'{OUT}/{a}.tmp','wb'),4); os.replace(f'{OUT}/{a}.tmp',f'{OUT}/{a}.pk'); os.remove(f'{OUT}/{a}.gff.gz'); break
        except Exception as e:
            c=getattr(e,'code',0)
            if c==404: print(a,404,flush=True); break
            if c==429:
                with lock: nxt[0]+=5
            time.sleep(2*(k+1))
    else:
        st[1]+=1; return
    st[0]+=1
    if st[0]%500==0: print(st,len(L),round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(5) as ex: list(ex.map(go,L))
print('DONE',st,flush=True)
