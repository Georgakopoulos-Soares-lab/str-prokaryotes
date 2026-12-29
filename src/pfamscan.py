# compares chosen proteins with all Pfam profiles (gathering thresholds) and writes the domains found
import sys, gzip, pickle, pyhmmer, collections
from pyhmmer.easel import TextSequence, DigitalSequenceBlock, Alphabet
N = sys.argv[1]
S = pickle.load(open(N + '/scr/annot_in.pkl', 'rb'))          # name -> protein sequence
ab = Alphabet.amino()
sq = DigitalSequenceBlock(ab, [TextSequence(name=k.encode(), sequence=v.replace('*', 'X')).digitize(ab) for k, v in S.items()])
out = collections.defaultdict(list); n = 0
with gzip.open(N + '/pfam/Pfam-A.hmm.gz', 'rb') as g, pyhmmer.plan7.HMMFile(g) as f:
    for hits in pyhmmer.hmmsearch(f, sq, cpus=2, bit_cutoffs='gathering'):
        n += 1
        q = hits.query
        for h in hits:
            if h.included:
                nm = h.name.decode() if isinstance(h.name, bytes) else h.name
                dec = lambda x: x.decode() if isinstance(x, bytes) else x
                out[nm].append((dec(q.accession), dec(q.name), dec(q.description), h.score, h.evalue))
for k in out: out[k].sort(key=lambda x: -x[3])
pickle.dump(dict(out), open(N + '/scr/annot_out.pkl', 'wb'))
print('profiles', n, 'proteins', len(S), 'with a domain', len(out))
