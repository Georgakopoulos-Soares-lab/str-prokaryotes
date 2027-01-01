# runs with enough P. aeruginosa, and the bases needed for about 35-fold depth
import glob,os,numpy as np,pandas as pd
s=pd.read_pickle('spt/sel.pkl').drop_duplicates('acc').set_index('acc'); R=[]
for f in glob.glob('spt/probe/*.npz'):
    z=np.load(f); a=os.path.basename(f)[:-4]; R.append((a,z['counts'].sum(1).mean()/(float(z['bases'])/1e6),s.mbases[a],s.bioproject[a]))
R=pd.DataFrame(R,columns='run r mbases project'.split()); R['need']=(35/R.r.clip(lower=1e-9)).clip(upper=np.minimum(R.mbases,5000)); R=R[R.r*R.need>=10].sort_values('need')
open('spt/full.txt','w').write(''.join(f'{a} {int(n*1e6)}\n' for a,n in zip(R.run,R.need))); print(len(R),'runs',round(R.need.sum()/1e3),'Gb'); print(R.project.value_counts().to_dict())
