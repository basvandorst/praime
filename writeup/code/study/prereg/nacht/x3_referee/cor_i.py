import sys, random

M = 12
Q = 1 << M
MOD = (1 << 12) | (1 << 6) | (1 << 4) | (1 << 1) | 1
EXP = [0] * (2 * Q)
LOG = [0] * Q
x = 1
for i in range(Q - 1):
    EXP[i] = x
    LOG[x] = i
    x <<= 1
    if x & Q:
        x ^= MOD
assert len(set(EXP[:Q - 1])) == Q - 1
for i in range(Q - 1, 2 * Q):
    EXP[i] = EXP[i - (Q - 1)]


def mul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[LOG[a] + LOG[b]]


def inv(a):
    return EXP[(Q - 1) - LOG[a]]


def polymulmod(f, g, h):
    n = len(h) - 1
    r = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            la = LOG[a]
            for j, b in enumerate(g):
                if b:
                    r[i + j] ^= EXP[la + LOG[b]]
    for i in range(len(r) - 1, n - 1, -1):
        c = r[i]
        if c:
            lc = LOG[c]
            for j in range(n):
                if h[j]:
                    r[i - n + j] ^= EXP[lc + LOG[h[j]]]
            r[i] = 0
    return (r + [0] * n)[:n]


def nfactors(h):
    n = len(h) - 1
    xq = [0, 1] + [0] * (n - 2)
    for _ in range(M):
        xq = polymulmod(xq, xq, h)
    rows = []
    cur = [1] + [0] * (n - 1)
    for i in range(n):
        row = list(cur)
        row[i] ^= 1
        rows.append(row)
        cur = polymulmod(cur, xq, h)
    rk = 0
    col = 0
    for col in range(n):
        p = None
        for i in range(rk, n):
            if rows[i][col]:
                p = i
                break
        if p is None:
            continue
        rows[rk], rows[p] = rows[p], rows[rk]
        iv = inv(rows[rk][col])
        prow = [mul(iv, c) for c in rows[rk]]
        rows[rk] = prow
        for i in range(n):
            if i != rk and rows[i][col]:
                f = rows[i][col]
                rows[i] = [a ^ mul(f, b) for a, b in zip(rows[i], prow)]
        rk += 1
    return n - rk


def dickson(n):
    a, b = [0], [0, 1]
    for _ in range(n - 1):
        c = [0] + b
        for i, v in enumerate(a):
            c[i] ^= v
        a, b = b, c
    return b


def run(name, L, d):
    irr = sgn_ok = sep = 0
    for alpha in range(Q):
        h = list(L)
        h[0] ^= alpha
        r = nfactors(h)
        sep += 1
        if r == 1:
            irr += 1
        if (d - r) % 2 == (d - 1) % 2:
            sgn_ok += 1
    c = d * irr / sgn_ok if sgn_ok else float('nan')
    print('%s d=%d over F_%d: alpha with L-alpha irreducible %d, with sign (-1)^(d-1) %d, c = %.3f' % (name, d, Q, irr, sgn_ok, c), flush=True)


which = sys.argv[1:]
for n in [int(w) for w in which]:
    run('Dickson D_%d(x,1)' % n, dickson(n), n)
rng = random.Random(4711)
L = [rng.randrange(2) for _ in range(13)] + [1]
run('random L %s' % L, L, 13)
