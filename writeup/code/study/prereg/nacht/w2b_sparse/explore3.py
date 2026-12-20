from tri_lib import *
from collections import Counter
rows = load('tri_train.txt')
N = 300
for res in (1, 2, 4, 6, 7):
    rc = Counter(); tot = 0
    for n in range(100, N + 1):
        if n % 8 != res: continue
        for k in range(1, n):
            r, pat = rows[(n, k)]
            if r > 0 and swan_odd(n, k):
                rc[r] += 1; tot += 1
    print(res, tot, ' '.join('%d:%.4f' % (r, rc[r] / tot) for r in sorted(rc)[:8]))
print('n%8==4 per n: n T A klist')
for n in range(4, N + 1, 8):
    ks = [k for k in range(1, n // 2 + 1) if rows[(n, k)][0] == 1]
    print(n, len(ks) * 2 - (1 if n // 2 in ks else 0), ks)
