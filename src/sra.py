"""Public runs of the Sequence Read Archive (Open Data copy at Amazon): download to a scratch folder, use, delete.
SCRATCH: folder for the downloads (default: system temporary folder); a run larger than BIG is read over the network without a download"""
import os,subprocess,tempfile,contextlib,uuid
URL='https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}'; SCRATCH=os.environ.get('SCRATCH',tempfile.gettempdir()); BIG=1.5e9
@contextlib.contextmanager
def local(run):
    u=URL.format(run); h=subprocess.run(['curl','-sfI','-m','60',u],capture_output=True,text=True).stdout.lower(); n=[int(l.split(':')[1]) for l in h.split('\n') if l.startswith('content-length')]
    if not n or n[-1]>BIG: yield u; return
    f=os.path.join(SCRATCH,f'{run}_{uuid.uuid4().hex[:6]}')
    try: subprocess.run(['curl','-sf','--retry','3','-m','600','-o',f,u]); yield f if os.path.exists(f) and os.path.getsize(f)==n[-1] else u
    finally:
        if os.path.exists(f): os.remove(f)
