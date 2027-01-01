# exact permutation test of the rate of STR change with and without mismatch repair, from Supplementary Data 13
# python 52_mismatch_repair_permutation_test.py <folder 3_Supplementary_Data>
# Ara-3 has a phase with intact repair and a phase without it. Its two phases are exchanged only with each other.
import sys, glob, itertools, numpy as np, pandas as pd
f = glob.glob(sys.argv[1] + '/Supplementary_Data_13_*.xlsx')[0]; r = pd.read_excel(f, sheet_name='Rates'); r = r[r.gens >= 15000]
a = r[r.phase == 'MMR+'].set_index('pop').repeat_changes_per_10k_gen; b = r[r.phase == 'MMR-'].set_index('pop').repeat_changes_per_10k_gen
both = a.index.intersection(b.index); one = pd.concat([a.drop(both), b.drop(both)]).values; n = len(b) - len(both)
print('phases', len(a), len(b), 'in both groups', list(both), 'medians', a.median(), b.median(), 'ratio', b.median() / a.median())
def test(x, k, pairs=()):                # p of the difference in means: twice the smaller tail
    D = []
    for c in itertools.combinations(range(len(x)), k):
        m = np.isin(np.arange(len(x)), c)
        for s in itertools.product((0, 1), repeat=len(pairs)):
            lost = [p[i] for p, i in zip(pairs, s)]; intact = [p[1 - i] for p, i in zip(pairs, s)]; D.append(np.mean([*x[m], *lost]) - np.mean([*x[~m], *intact]))
    return np.array(D)
def p(D, obs): return min(1, 2 * min((D >= obs - 1e-9).mean(), (D <= obs + 1e-9).mean()))
D = test(one, n, [(b[q], a[q]) for q in both]); print('Ara-3 exchanged within itself: arrangements', len(D), 'p = %.4f' % p(D, b.mean() - a.mean()))
x = pd.concat([a.drop(both), b]).values; D = test(x, len(b)); print('only the phase without repair of Ara-3: arrangements', len(D), 'p = %.4f' % p(D, b.mean() - a.drop(both).mean()))
# without Ara-3, and with the absolute difference in medians as the statistic
def medians(u, v):
    x = np.r_[u, v]; o = abs(np.median(v) - np.median(u)); D = [abs(np.median(x[list(c)]) - np.median(np.delete(x, c))) for c in itertools.combinations(range(len(x)), len(v))]; return np.mean(np.array(D) >= o - 1e-9)
u, v = a.drop(both), b.drop(both); D = test(pd.concat([u, v]).values, len(v)); print('without Ara-3: arrangements', len(D), 'p = %.4f' % p(D, v.mean() - u.mean()), 'ratio of medians %.1f' % (v.median() / u.median()))
print('absolute difference in medians: only the phase without repair of Ara-3 p = %.4f, without Ara-3 p = %.4f' % (medians(u, b), medians(u, v)))
