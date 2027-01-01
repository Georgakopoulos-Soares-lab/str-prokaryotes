import pandas as pd,time; from run import one; from concurrent.futures import ProcessPoolExecutor
m=pd.read_pickle('mali.pkl'); m=m[(m.study_group=='Very severe case')&(m.mb>=100)].sort_values('mb',ascending=False); print(len(m),m.death.value_counts().to_dict(),flush=True)
with ProcessPoolExecutor(2) as e:
    for i,_ in enumerate(e.map(one,[(r,'inf','1e9') for r in m.run])): print(i,end=' ',flush=True)
print('DONE')
