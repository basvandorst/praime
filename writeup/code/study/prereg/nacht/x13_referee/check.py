import random, sys

def deg(a):
    return a.bit_length() - 1

def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r

def pdivmod(a, m):
    q = 0
    dm = deg(m)
    while a and deg(a) >= dm:
        s = deg(a) - dm
        q ^= 1 << s
        a ^= m << s
    return q, a

def pmod(a, m):
    return pdivmod(a, m)[1]

def pgcd(a, b):
    while b:
        a, b = b, pmod(a, b)
    return a

def deriv(a):
    r = 0
    i = 1
    while (1 << i) <= a:
        if (a >> i) & 1 and i & 1:
            r ^= 1 << (i - 1)
        i += 1
    return r

def nfactors(f):
    n = deg(f)
    rows = []
    x2 = pmod(4, f) if n > 2 else pmod(4, f)
    cur = 1
    for i in range(n):
        rows.append(cur ^ (1 << i))
        cur = pmod(pmul(cur, x2), f)
    rank = 0
    piv = {}
    for r in rows:
        while r:
            h = deg(r)
            if h in piv:
                r ^= piv[h]
            else:
                piv[h] = r
                rank += 1
                break
    return n - rank

def lam(f):
    return -1 if nfactors(f) & 1 else 1

def bareiss_det(M):
    n = len(M)
    M = [row[:] for row in M]
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k]), None)
            if sw is None:
                return 0
            M[k], M[sw] = M[sw], M[k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = pmul(M[i][j], M[k][k]) ^ pmul(M[i][k], M[k][j])
                q, r = pdivmod(num, prev)
                assert r == 0
                M[i][j] = q
        prev = M[k][k]
    return M[n - 1][n - 1]

def crit_poly(L):
    A = 0
    j = 0
    i = 1
    while (1 << i) <= L:
        if (L >> i) & 1:
            A ^= 1 << ((i - 1) // 2)
        i += 2
    a = deg(A)
    if a < 1:
        return None
    M = [[0] * a for _ in range(a)]
    for j in range(a):
        col = pmod(pmul(1 << j, L), A)
        for i in range(a):
            M[i][j] = (col >> i) & 1
    for i in range(a):
        M[i][i] ^= 2
    return bareiss_det(M)

def compose(F, L):
    r = 0
    for i in range(deg(F), -1, -1):
        r = pmul(r, L) ^ ((F >> i) & 1)
    return r

def jacobi2(d):
    return 1 if d % 8 in (1, 7) else -1

def predicted(L, d):
    if d % 2:
        return jacobi2(d)
    m = d // 2
    l2 = (L >> (d - 2)) & 1
    if m % 2 == 0:
        return -1 if (m // 2) % 2 else 1
    return -1 if ((m - 1) // 2 + l2) % 2 else 1

def measure(L, d, rng, tries):
    R = crit_poly(L)
    R2 = pmul(R, R)
    vals = []
    for _ in range(tries):
        j = rng.choice([1, 3, 5])
        G = (1 << j) | rng.getrandbits(j)
        F = 1 ^ pmul(R2, G)
        if pgcd(F, deriv(F)) != 1:
            continue
        f = compose(F, L)
        if pgcd(f, deriv(f)) != 1:
            continue
        lf = lam(F)
        eps = lam(f) * (lf if d % 2 else 1)
        vals.append(eps)
    return vals

def main():
    seed = int(sys.argv[1])
    nL = int(sys.argv[2])
    rng = random.Random(seed)
    tot = bad = incons = 0
    for d in list(range(3, 16, 2)) + list(range(4, 17, 2)):
        for _ in range(nL):
            while True:
                L = (1 << d) | rng.getrandbits(d)
                if d % 2 == 0:
                    L |= 1 << (d - 1)
                if deriv(L):
                    break
            vals = measure(L, d, rng, 3)
            if not vals:
                continue
            if len(set(vals)) > 1:
                incons += 1
            p = predicted(L, d)
            tot += 1
            if vals[0] != p:
                bad += 1
                print("MISMATCH", d, bin(L), vals, p)
        print("d", d, "done", tot, bad, incons, flush=True)
    print("seed", seed, "L tested", tot, "mismatches", bad, "inconsistent-within-L", incons)

main()
