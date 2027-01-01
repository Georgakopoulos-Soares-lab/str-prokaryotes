import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import pandas as pd; from run import one; from concurrent.futures import ProcessPoolExecutor
d=pd.read_pickle(STR_WORK+'/outcome/isolates/mg.pkl'); d=d[d.bioproject=='PRJNA685168'].sort_values('mbases')
with ProcessPoolExecutor(4) as e:
    for i,_ in enumerate(e.map(one,[(r,'gut','1.5e9') for r in d.acc[:44]])): print(i,end=' ',flush=True)
print('DONE')
