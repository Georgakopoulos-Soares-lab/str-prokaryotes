# genomes with TIGR02436 and all others of the same genera, from NCBI: python 2_get_genomes.py <tables> <work folder> [number]
from shared import *
import time, gzip, urllib.request
sel = np.flatnonzero(hT | np.isin(genus, list(set(genus[hT]) - {''}))); sel = np.random.default_rng(3).permutation(sel); print(len(sel), 'genomes')
for i in sel[:int(sys.argv[3]) if len(sys.argv) > 3 else None]:
    f = f'{W}/fna/{Q.index[i]}.fna.gz'
    if os.path.exists(f): continue
    p = Q.ftp_path.iloc[i].replace('ftp://', 'https://').rstrip('/'); u = p + '/' + p.split('/')[-1] + '_genomic.fna.gz'
    for k in range(5):
        try: b = urllib.request.urlopen(u, timeout=90).read(); gzip.decompress(b); open(f, 'wb').write(b); break
        except Exception as e: err = e; time.sleep(2 + 4 * k)
    else: print(Q.index[i], err)
    time.sleep(.3)
