from model import *
rows = load('tri_train.txt')
irr = lambda m, kk: (m == 1) or (m, kk) in rows and rows[(m, kk)][0] == 1
N = 300
for lo in (20, 100, 200):
    by = {}
    for n in range(lo, N + 1):
        for k in range(1, n):
            g = 1 if math.gcd(n, k) == 1 else 2
            key = (n % 8, g)
            b = by.setdefault(key, [0, 0.0])
            b[0] += rows[(n, k)][0] == 1; b[1] += EC(n, k, irr)
    for g in (1, 2):
        t = sum(v[0] for kk, v in by.items() if kk[1] == g); e = sum(v[1] for kk, v in by.items() if kk[1] == g)
        print(lo, 'gcd1' if g == 1 else 'gcd>1', 'T %d E %.1f r %.3f' % (t, e, t / e), ' | '.join('%d:%d/%.1f' % (kk[0], v[0], v[1]) for kk, v in sorted(by.items()) if kk[1] == g))
