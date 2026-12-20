import sys, random


def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


class P:
    def __init__(self, p):
        self.p = p
        self.inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]

    def add(self, f, g):
        n = max(len(f), len(g))
        return trim([((f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0)) % self.p for i in range(n)])

    def neg(self, f):
        return [(-c) % self.p for c in f]

    def sub(self, f, g):
        return self.add(f, self.neg(g))

    def mul(self, f, g):
        if not f or not g:
            return []
        h = [0] * (len(f) + len(g) - 1)
        for i, a in enumerate(f):
            if a:
                for j, b in enumerate(g):
                    h[i + j] += a * b
        return trim([c % self.p for c in h])

    def divmod(self, f, g):
        f = list(f)
        dg = len(g) - 1
        if len(f) - 1 < dg:
            return [], trim(f)
        li = self.inv[g[-1]]
        qt = [0] * (len(f) - dg)
        for i in range(len(f) - 1 - dg, -1, -1):
            c = f[i + dg] * li % self.p
            qt[i] = c
            if c:
                for j, b in enumerate(g):
                    f[i + j] = (f[i + j] - c * b) % self.p
        return trim(qt), trim(f[:dg])

    def mod(self, f, g):
        return self.divmod(f, g)[1]

    def gcd(self, f, g):
        while g:
            f, g = g, self.mod(f, g)
        if not f:
            return f
        return [c * self.inv[f[-1]] % self.p for c in f]

    def deriv(self, f):
        return trim([i * f[i] % self.p for i in range(1, len(f))])

    def compose(self, F, L):
        r = []
        for c in reversed(F):
            r = self.mul(r, L)
            r = self.add(r, [c])
        return r

    def powmod(self, f, e, m):
        r, b = [1], self.mod(f, m)
        while e:
            if e & 1:
                r = self.mod(self.mul(r, b), m)
            b = self.mod(self.mul(b, b), m)
            e >>= 1
        return r

    def nfac_sqfree(self, h):
        n = len(h) - 1
        if n <= 1:
            return n
        p = self.p
        xp = self.powmod([0, 1], p, h)
        rows = []
        cur = [1]
        for i in range(n):
            row = cur + [0] * (n - len(cur))
            row[i] = (row[i] - 1) % p
            rows.append(row)
            cur = self.mod(self.mul(cur, xp), h)
        rk = 0
        for col in range(n):
            piv = None
            for i in range(rk, n):
                if rows[i][col]:
                    piv = i
                    break
            if piv is None:
                continue
            rows[rk], rows[piv] = rows[piv], rows[rk]
            iv = self.inv[rows[rk][col]]
            rows[rk] = [c * iv % p for c in rows[rk]]
            for i in range(n):
                if i != rk and rows[i][col]:
                    f = rows[i][col]
                    rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rk])]
            rk += 1
        return n - rk

    def omega(self, f):
        if len(f) <= 1:
            return 0
        df = self.deriv(f)
        if not df:
            return self.omega_root(f)
        g = self.gcd(f, df)
        if len(g) == 1:
            return self.nfac_sqfree(f)
        return self.omega(g) + self.omega(self.divmod(f, g)[0])

    def omega_root(self, f):
        g = [f[i] for i in range(0, len(f), self.p)]
        return self.p * self.omega(g)

    def lam(self, f):
        return -1 if self.omega(f) % 2 else 1


def det_poly(K, mat):
    n = len(mat)
    mat = [row[:] for row in mat]
    prev = [1]
    sign = 1
    for k in range(n - 1):
        piv = None
        for i in range(k, n):
            if mat[i][k]:
                piv = i
                break
        if piv is None:
            return []
        if piv != k:
            mat[k], mat[piv] = mat[piv], mat[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = K.sub(K.mul(mat[i][j], mat[k][k]), K.mul(mat[i][k], mat[k][j]))
                qt, rr = K.divmod(num, prev)
                assert not rr
                mat[i][j] = qt
            mat[i][k] = []
        prev = mat[k][k]
    r = mat[n - 1][n - 1]
    return r if sign == 1 else K.neg(r)


def disc_t(K, L):
    d = len(L) - 1
    f = [[c] if c else [] for c in L]
    f[0] = K.sub(f[0], [0, 1])
    g = [[c] if c else [] for c in K.deriv(L)]
    e = len(g) - 1
    n = d + e
    mat = [[[] for _ in range(n)] for _ in range(n)]
    for i in range(e):
        for j, c in enumerate(reversed(f)):
            mat[i][i + j] = c
    for i in range(d):
        for j, c in enumerate(reversed(g)):
            mat[e + i][i + j] = c
    res = det_poly(K, mat)
    s = (d * (d - 1) // 2) % 2
    return K.neg(res) if s else res


def factor_t(K, f, maxdeg):
    out = []
    f = list(f)
    lc = f[-1]
    f = [c * K.inv[lc] % K.p for c in f]
    dd = 1
    while len(f) > 1 and dd <= len(f) - 1:
        found = False
        for code in range(K.p ** dd):
            g = []
            c = code
            for _ in range(dd):
                g.append(c % K.p)
                c //= K.p
            g.append(1)
            qt, rr = K.divmod(f, g)
            if not rr:
                e = 0
                while True:
                    qt, rr = K.divmod(f, g)
                    if rr:
                        break
                    f = qt
                    e += 1
                out.append((g, e))
                found = True
        dd += 1
    return lc, out


def eta(K, a):
    a %= K.p
    if a == 0:
        return 0
    return 1 if pow(a, (K.p - 1) // 2, K.p) == 1 else -1


def jacobi(K, F, pi):
    n = len(pi) - 1
    v = K.powmod(F, (K.p ** n - 1) // 2, pi)
    if v == [1]:
        return 1
    if v == [K.p - 1]:
        return -1
    return 0


def main():
    seed = int(sys.argv[1])
    rng = random.Random(seed)
    for p, nL, dmax in ((3, 60, 8), (5, 40, 6), (7, 25, 5)):
        K = P(p)
        tot = bad = 0
        for _ in range(nL):
            d = rng.randint(2, dmax)
            L = [rng.randrange(p) for _ in range(d)] + [1]
            dL = K.deriv(L)
            if not dL:
                continue
            e = len(dL) - 1
            D = disc_t(K, L)
            lcD, fac = factor_t(K, D, len(D))
            D1 = [pi for pi, m in fac if m % 2]
            lcp = dL[-1]
            eps0 = eta(K, (-1) ** ((d * (d - 1) // 2 + d * e) % 2) * pow(lcp, d, p))
            for _ in range(12):
                k = rng.randint(1, 4)
                F = [rng.randrange(p) for _ in range(k)] + [1]
                if len(K.gcd(F, D)) > 1:
                    continue
                lhs = K.lam(K.compose(F, L))
                rhs = K.lam(F) ** d * eps0 ** k
                for pi in D1:
                    rhs *= jacobi(K, F, pi)
                tot += 1
                bad += lhs != rhs
        print('Theorem 3, p=%d seed=%d: %d tests, %d mismatches' % (p, seed, tot, bad), flush=True)


main()
