import numpy as np, math, sympy, json, time
from lib7z import *
lo, hi = 300000, 320000
spf = np.zeros(hi+1, dtype=np.int64)
for p in sympy.primerange(2, hi+1):
    m = spf[p::p] == 0; idx = np.arange(p, hi+1, p)[m]; spf[idx] = p
def is_sqfree(n):
    return all(e == 1 for e in sympy.factorint(n).values())
rows = []; t0 = time.time()
K = int(6*math.sqrt(hi))+50; sq = sqfree_mask(K)
for N in range(lo+1, hi+1, 2):
    if not is_sqfree(N): continue
    v = vN(N); y = math.sqrt(N)
    chi, k = chi_arr(N, K)
    T = float(np.sum((chi*w_of(v, k/y))[sq]))
    h1 = int(spf[N]); rows.append((N, N % 4, h1, T, sympy.isprime(N)))
print('N count', len(rows), 'time %.0f s' % (time.time()-t0))
json.dump(rows, open('main_range.json', 'w'))
