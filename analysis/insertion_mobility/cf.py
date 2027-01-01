# run ColabFold on the CPU: bfloat16, which the CPU backend does not support, is switched off
import sys
import colabfold.batch as b
_r=b.run
def run(*a,**k): k['use_bfloat16']=False; return _r(*a,**k)
b.run=run
sys.argv[0]='colabfold_batch'; b.main()
