import sys
from collections import Counter, defaultdict
def irr_counts(N):
    I = [0] * (N + 1)
    for d in range(1, N + 1):
        s = 0
        for e in range(1, d + 1):
            if d % e == 0:
                m = d // e
                mu = mobius(m)
                s += mu * 2 ** e
        I[d] = s // d
    return I
def mobius(m):
    r, p = 1, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    if m > 1: r = -r
    return r
def model_rdist(n, R=20):
    I = irr_counts(n)
    poly = [[0] * (R + 1) for _ in range(n + 1)]
    poly[0][0] = 1
    for d in range(2, n + 1):
        for _ in range(I[d]) if I[d] < 50 else []:
            pass
    from math import comb
    for d in range(2, n + 1):
        new = [row[:] for row in poly]
        for j in range(1, I[d] + 1):
            if j * d > n: break
            cj = comb(I[d], j)
            for deg in range(n - j * d + 1):
                row = poly[deg]
                tgt = new[deg + j * d]
                for r in range(R + 1 - j):
                    if row[r]: tgt[r + j] += cj * row[r]
        poly = new
    return poly[n]
if __name__ == '__main__':
    path, nlo, nhi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    obs = defaultdict(Counter)
    for line in open(path):
        p = line.split()
        n, r = int(p[0]), int(p[4])
        if nlo <= n <= nhi and r > 0: obs[n][r] += 1
    tot_o = Counter(); tot_e = defaultdict(float)
    for n in sorted(obs):
        md = model_rdist(n)
        for par in (0, 1):
            so = sum(v for r, v in obs[n].items() if r % 2 == par)
            sm = sum(v for r, v in enumerate(md) if r % 2 == par)
            for r, v in enumerate(md):
                if r % 2 == par and v:
                    tot_e[r] += so * v / sm
        for r, v in obs[n].items(): tot_o[r] += v
    for r in sorted(set(tot_o) | set(k for k in tot_e if tot_e[k] > 0.5)):
        e = tot_e[r]; o = tot_o[r]
        print(r, o, round(e, 1), round((o - e) / max(e, 1) ** .5, 1))
