import random, sys

R_ = int(sys.argv[1])
MODP = {1: 0b11, 2: 0b111, 3: 0b1011}[R_]
Q = 1 << R_
MUL = [[0] * Q for _ in range(Q)]
for x in range(Q):
    for y in range(Q):
        r = 0
        a, b = x, y
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            if a & Q:
                a ^= MODP
            b >>= 1
        MUL[x][y] = r
INV = [0] * Q
for x in range(1, Q):
    for y in range(1, Q):
        if MUL[x][y] == 1:
            INV[x] = y

def tr(x):
    s, y = 0, x
    for _ in range(R_):
        s ^= y
        y = MUL[y][y]
    return s

def norm(p):
    while p and p[-1] == 0:
        p.pop()
    return p

def add(a, b):
    n = max(len(a), len(b))
    return norm([(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)])

def mul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            row = MUL[x]
            for j, y in enumerate(b):
                if y:
                    r[i + j] ^= row[y]
    return norm(r)

def divmod_(a, m):
    a = a[:]
    dm = len(m) - 1
    il = INV[m[-1]]
    q = [0] * max(len(a) - dm, 1)
    while len(a) - 1 >= dm and a:
        s = len(a) - 1 - dm
        c = MUL[a[-1]][il]
        q[s] = c
        for i, y in enumerate(m):
            a[i + s] ^= MUL[c][y]
        norm(a)
    return norm(q), a

def mod(a, m):
    return divmod_(a, m)[1]

def gcd(a, b):
    while b:
        a, b = b, mod(a, b)
    return a

def deriv(a):
    return norm([a[i] if i % 2 else 0 for i in range(1, len(a))])

def powmod(b, e, m):
    r = [1]
    while e:
        if e & 1:
            r = mod(mul(r, b), m)
        b = mod(mul(b, b), m)
        e >>= 1
    return r

def nfactors(f):
    n = len(f) - 1
    xq = powmod([0, 1], Q, f)
    rows = []
    cur = [1]
    for i in range(n):
        row = cur + [0] * (n - len(cur))
        row[i] ^= 1
        rows.append(row)
        cur = mod(mul(cur, xq), f)
    rank = 0
    col = 0
    for col in range(n):
        p = next((i for i in range(rank, n) if rows[i][col]), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        iv = INV[rows[rank][col]]
        pr = [MUL[iv][x] for x in rows[rank]]
        rows[rank] = pr
        for i in range(n):
            if i != rank and rows[i][col]:
                c = rows[i][col]
                rows[i] = [x ^ MUL[c][y] for x, y in zip(rows[i], pr)]
        rank += 1
    return n - rank

def lam(f):
    return -1 if nfactors(f) & 1 else 1

def bareiss_det(M):
    n = len(M)
    M = [[e[:] for e in row] for row in M]
    prev = [1]
    for k in range(n - 1):
        if not M[k][k]:
            sw = next((i for i in range(k + 1, n) if M[i][k]), None)
            if sw is None:
                return []
            M[k], M[sw] = M[sw], M[k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = add(mul(M[i][j], M[k][k]), mul(M[i][k], M[k][j]))
                q, r = divmod_(num, prev)
                assert not r
                M[i][j] = q
        prev = M[k][k]
    return M[n - 1][n - 1]

def crit_monic(L):
    A = norm([L[i] for i in range(1, len(L), 2)])
    sq = []
    for c in A:
        y = c
        for _ in range(R_ - 1):
            y = MUL[y][y]
        sq.append(y)
    A = norm(sq)
    a = len(A) - 1
    if a < 1:
        return None
    M = [[[] for _ in range(a)] for _ in range(a)]
    for j in range(a):
        col = mod(mul([0] * j + [1], L), A)
        for i in range(a):
            M[i][j] = [col[i]] if i < len(col) and col[i] else []
    for i in range(a):
        M[i][i] = add(M[i][i], [0, 1])
    R = bareiss_det(M)
    il = INV[R[-1]]
    return [MUL[il][x] for x in R]

def compose(F, L):
    r = []
    for c in reversed(F):
        r = add(mul(r, L), [c] if c else [])
    return r

def chi(x):
    return -1 if tr(x) else 1

def predicted(L, d):
    if d % 2:
        j = 1 if d % 8 in (1, 7) else -1
        return j ** R_
    m = d // 2
    if m % 2 == 0:
        return (-1) ** (R_ * (m // 2))
    l1, l2 = L[d - 1], L[d - 2]
    u = MUL[l2][INV[MUL[l1][l1]]]
    return (-1) ** (R_ * ((m - 1) // 2)) * chi(u)

def main():
    seed = int(sys.argv[2])
    nL = int(sys.argv[3])
    dmax = int(sys.argv[4])
    rng = random.Random(seed)
    tot = bad = incons = 0
    for d in list(range(3, dmax + 1, 2)) + list(range(4, dmax + 1, 2)):
        for _ in range(nL):
            while True:
                L = [rng.randrange(Q) for _ in range(d)] + [1]
                if d % 2 == 0:
                    L[d - 1] = rng.randrange(1, Q)
                if deriv(L):
                    break
            R = crit_monic(L)
            R2 = mul(R, R)
            vals = []
            for _ in range(2):
                j = rng.choice([1, 3])
                G = [rng.randrange(Q) for _ in range(j)] + [1]
                F = add([1], mul(R2, G))
                if len(gcd(F, deriv(F))) != 1:
                    continue
                f = compose(F, L)
                if len(gcd(f, deriv(f))) != 1:
                    continue
                e = lam(f) * (lam(F) if d % 2 else 1)
                vals.append(e)
            if not vals:
                continue
            tot += 1
            if len(set(vals)) > 1:
                incons += 1
            p = predicted(L, d)
            if vals[0] != p:
                bad += 1
                print("MISMATCH", d, L, vals, p, flush=True)
        print("d", d, tot, bad, incons, flush=True)
    print("q", Q, "seed", seed, "L tested", tot, "mismatches", bad, "inconsistent", incons)

main()
