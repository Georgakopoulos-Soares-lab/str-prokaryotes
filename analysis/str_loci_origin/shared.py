"""Tables shared by the steps in this folder. See README.md."""
import os, sys
import numpy as np, pandas as pd, pickle
N, W = sys.argv[1], sys.argv[2]          # folder with panelgenes.npz and final2.pkl; folder for results
os.makedirs(W + '/fna', exist_ok=True)
TIG, GXX, DUF1, DUF2 = 'TIGR02436', 'GxxExxY', 3639, 3160      # DUF559 under its two names
z = np.load(N + '/panelgenes.npz'); GT = z['GT']; panel = z['panel']
T, X = 1978, 6600                        # positions of TIGR02436 and GxxExxY in the list of product names, z['pl']
Q = pickle.load(open(N + '/final2.pkl', 'rb'))['Q'].reindex(panel); ng = len(Q)
genus = Q.gtdb_taxonomy.str.extract(r'(g__[^;]+)')[0].fillna('').values
phylum = Q.gtdb_taxonomy.str.extract(r'p__([^;]+)')[0].fillna('').values
hT = np.bincount(GT[GT[:, 5] == T, 0], minlength=ng) > 0     # genomes with TIGR02436
hX = np.bincount(GT[GT[:, 5] == X, 0], minlength=ng) > 0
rl = np.zeros(ng * 32, np.int64); np.maximum.at(rl, GT[:, 0].astype(np.int64) * 32 + GT[:, 1], GT[:, 3])   # length of each replicon, to the last gene
size = rl.reshape(ng, 32).sum(1)
def canon(u):                            # same name for every rotation and both strands of a unit
    r = u.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    return min(x[i:] + x[:i] for x in (u, r) for i in range(len(u)))
