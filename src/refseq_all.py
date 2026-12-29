# streams every RefSeq bacterial and archaeal genomic volume; adds up STR totals per draft assembly (WGS prefix); keeps long arrays with flanks
import sys,os,json,time,threading,queue,urllib.request,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import agglib as al
from isal import igzip
OUT=sys.argv[1]; NC=int(sys.argv[2]); NW=int(sys.argv[3]); os.makedirs(OUT+'/hits',exist_ok=True)
vols=json.load(open(OUT+'/volumes.json')); CK=OUT+'/totals.npz'; names={}; cap=700000; done=set()
F=[f for f in al.AD.names if f not in('name0','nameln')]; A=np.zeros(cap,al.AD)
if os.path.exists(CK):
    z=np.load(CK); n=len(z['names']); names={k:i for i,k in enumerate(z['names'].tolist())}; done=set(z['done'].tolist())
    for f in F: A[f][:n]=z[f]
todo=[v for v in vols if v[0] not in done]; print('todo',len(todo),'done',len(done),flush=True)
qi=queue.Queue(); [qi.put(v) for v in todo]; qd=queue.Queue(4); lock=threading.Lock(); t0=time.time(); st=dict(z=0,b=0,v=0,rec=0,err=0,used=0)
def down():
    while True:
        try: v=qi.get_nowait()
        except queue.Empty: return
        for k in range(7):
            try:
                with urllib.request.urlopen(v[1],timeout=90) as r: L=int(r.headers['Content-Length']); b=r.read()
                assert len(b)==L; break
            except Exception as e:
                b=None; time.sleep(min(60,5*2**k)*(2 if getattr(e,'code',0)==429 else 1))
        if b is None: print('FAILED',v[0],flush=True); st['err']+=1; continue
        qd.put((v[0],b))
def work():
    while True:
        it=qd.get()
        if it is None: return
        name,z=it
        try: fa=igzip.decompress(z)
        except Exception as e: print('BAD',name,repr(e)[:100],flush=True); st['err']+=1; continue
        R,nm,H,seen=al.scan(fa); nb=len(fa); del fa
        with lock:
            ix=np.array([names.setdefault(x,len(names)) for x in nm],np.int64)
            if len(ix):
                for f in F: np.add.at(A[f],ix,R[f])
                H['rec']=ix[H['rec']]; np.save(f'{OUT}/hits/{name}.npy',H)
            done.add(name); st['z']+=len(z); st['b']+=nb; st['v']+=1; st['rec']+=seen; st['used']+=int(R['len'].sum())
            if st['v']%25==0: d=time.time()-t0; print(st['v'],'/',len(todo),'asm',len(names),f"{st['used']/1e9:.0f} Gb used of {st['b']/1e9:.0f}, {st['z']/1e6/d:.0f} MB/s down, eta {d/st['z']*(TOT-st['z'])/60:.0f} min",flush=True)
            if st['v']%400==0: save()
def save():
    n=len(names); np.savez(CK+'.tmp.npz',names=np.array(list(names)),done=np.array(sorted(done)),**{f:A[f][:n] for f in F}); os.replace(CK+'.tmp.npz',CK)
TOT=sum(v[2] for v in todo)
D=[threading.Thread(target=down) for _ in range(NC)]; Wk=[threading.Thread(target=work) for _ in range(NW)]; [t.start() for t in D+Wk]; [t.join() for t in D]; [qd.put(None) for _ in Wk]; [t.join() for t in Wk]; save(); print('DONE',st,len(names),round(time.time()-t0),flush=True)
