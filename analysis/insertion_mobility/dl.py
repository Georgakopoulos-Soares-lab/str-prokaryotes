import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,time,threading,subprocess
from concurrent.futures import ThreadPoolExecutor
os.chdir(STR_WORK+'/mobility/fna')
for f in os.listdir('.'):
    if f.endswith('.tmp'): os.remove(f)
lock=threading.Lock(); nxt=[time.time()]
def slot():   # at most 150 requests a minute
    with lock: t=max(time.time(),nxt[0]); nxt[0]=t+60/150
    time.sleep(max(0,t-time.time()))
def get(l):
    a,u=l.split()
    if os.path.exists(a+'.fna.gz'): return 1
    for k in range(5):
        slot(); r=subprocess.run(['curl','-sf','-m','400','-o',a+'.tmp',u]).returncode
        if r==0 and subprocess.run(['gzip','-t',a+'.tmp']).returncode==0: os.rename(a+'.tmp',a+'.fna.gz'); return 1
        time.sleep(5*(k+1))
    return a
L=open(STR_WORK+'/mobility/dl2.txt').read().split('\n')[:-1]; t0=time.time()
with ThreadPoolExecutor(16) as ex: r=list(ex.map(get,L))
print(sum(x==1 for x in r),[x for x in r if x!=1][:20],round(time.time()-t0))
