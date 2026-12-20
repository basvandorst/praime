from model import *
rows = load('tri_train.txt')
irr = lambda m, kk: (m == 1) or ((m, kk) in rows and rows[(m, kk)][0] == 1)
P = {}
for (n, k) in rows:
    if n >= 30: P[(n, k)] = EC(n, k, irr) * (1.043 if math.gcd(n, k) == 1 else 1.0)
for dn, dk in ((1, 0), (2, 0), (4, 0), (6, 0), (8, 0), (16, 0), (0, 1), (0, 2), (0, 4), (0, 8), (1, 1), (2, 2), (2, 1), (1, 2)):
    both = 0; pe = 0.0
    for (n, k), p in P.items():
        q = P.get((n + dn, k + dk))
        if not q or not p or k + dk >= n + dn: continue
        if 2 * k > n: continue
        both += rows[(n, k)][0] == 1 and rows[(n + dn, k + dk)][0] == 1
        pe += p * q
    print((dn, dk), 'both', both, 'indep %.1f' % pe, 'ratio %.2f' % (both / pe if pe else 0))
