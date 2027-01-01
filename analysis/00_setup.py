# imports, paths and the tables that every later script uses
import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,sys,re,json,time,glob,pickle,shutil,subprocess,io,collections,gc,importlib,numpy as np,pandas as pd
W0=STR_WORK          # work folder; data live in $STR_WORK/.cache/ncbi, programs in its src folder
N=W0+'/.cache/ncbi'; sys.path.insert(0,N+'/src')
Rp0=pd.read_pickle(N+'/Rp0.pkl')     # finished replicons with repeat counts and assembly
FT=pd.read_pickle(N+'/FT.pkl')       # repeat counts per finished genome
CG=pd.read_pickle(N+'/CG.pkl')       # NCBI assembly summary
Q=pickle.load(open(N+'/final2.pkl','rb'))['Q']  # panel of 11,900 finished genomes with traits
Rp=Rp0[Rp0.asm.isin(set(Q.index))]
