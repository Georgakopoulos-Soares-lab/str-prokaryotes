# redraws every figure of the paper: python make_figures.py [name ...]
# If FIGURE_REF names the folder 2_Figures/PNG_600dpi of the data package, each drawing is compared with the published picture.
import os,sys,glob,subprocess,time,numpy as np
from PIL import Image; Image.MAX_IMAGE_PIXELS=None
H=os.path.dirname(os.path.abspath(__file__)); ref=os.environ.get('FIGURE_REF'); out=os.environ.get('FIGURE_OUT',os.path.join(H,'redrawn')); bad=0
for f in sorted(glob.glob(H+'/scripts/*.py')):
    n=os.path.basename(f)[:-3]
    if len(sys.argv)>1 and not any(a in n for a in sys.argv[1:]): continue
    t=time.time(); q=subprocess.run([sys.executable,'-W','ignore',f],capture_output=True,text=True,env={**os.environ,'PYTHONPATH':H+os.pathsep+os.environ.get('PYTHONPATH','')})
    if q.returncode: bad+=1; print('FAILED ',n,q.stderr.strip().split('\n')[-1][:200]); continue
    if not ref: print('drawn  ',n,f'({time.time()-t:.0f} s)',flush=True); continue
    a,b=[np.asarray(Image.open(p).convert('RGB')).astype(int) for p in (f'{out}/{n}.png',f'{ref}/{n}.png')]
    if a.shape!=b.shape: bad+=1; print('SIZE   ',n,a.shape,b.shape); continue
    d=100*(np.abs(a-b).max(2)>24).mean(); bad+=int(d>3); print('same   ' if d==0 else f'same drawing, letters rendered differently ({d:.1f}% of pixels)' if d<=3 else f'DIFFERS ({d:.1f}% of pixels)',n,f'({time.time()-t:.0f} s)',flush=True)
print(f'{bad} figures differ or failed' if bad else 'all figures agree with the published ones' if ref else f'all figures drawn in {out}'); sys.exit(bad>0)
