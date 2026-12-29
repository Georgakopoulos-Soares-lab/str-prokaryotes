
import numpy as np,scipy.linalg as sl,sys,time
A=sys.argv[1]; t=time.time(); K=np.load(A+'/xx.npy').astype(np.float64 if False else np.float32); m=K.mean(0); K-=m[None,:]; K-=m[:,None]; K+=m.mean(); K/=np.trace(K)/len(K); print('start',flush=True)
w,U=sl.eigh(K,driver='evd',overwrite_a=True,check_finite=False); np.save(A+'/w.npy',w); np.save(A+'/U.npy',U.astype(np.float32)); print('done',round(time.time()-t),flush=True)
