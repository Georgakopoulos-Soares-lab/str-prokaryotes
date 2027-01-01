import numpy as np
C=np.full(256,4,np.uint8)
for i,c in enumerate(b'ACGT'): C[c]=i
def enc(s): return C[np.frombuffer(s.encode(),np.uint8)]
def best(reg,TT,k=14):
    """reg: encoded sequence, TT: tips (n x k); returns match counts tips x positions"""
    n=len(reg)-k+1
    if n<=0: return np.zeros((len(TT),0),np.int8)
    m=np.zeros((len(TT),n),np.int8)
    for j in range(k): m+=(TT[:,j][:,None]==reg[j:j+n][None,:])
    return m
