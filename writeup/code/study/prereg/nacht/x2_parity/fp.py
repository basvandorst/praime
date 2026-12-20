import random


def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


class Fp:
    def __init__(self, p):
        self.p = p

    def add(self, f, g):
        p = self.p
        n = max(len(f), len(g))
        return trim([((f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0)) % p for i in range(n)])

    def sub(self, f, g):
        return self.add(f, [(-c) % self.p for c in g])

    def mul(self, f, g):
        if not f or not g:
            return []
        p = self.p
        h = [0] * (len(f) + len(g) - 1)
        for i, a in enumerate(f):
            if a:
                for j, b in enumerate(g):
                    h[i + j] = (h[i + j] + a * b) % p
        return trim(h)

    def scal(self, c, f):
        return trim([(c * a) % self.p for a in f])

    def inv(self, a):
        return pow(a, self.p - 2, self.p)

    def divmod(self, f, g):
        p = self.p
        f = f[:]
        dg = len(g) - 1
        ig = self.inv(g[-1])
        q = [0] * max(len(f) - dg, 1)
        while f and len(f) - 1 >= dg:
            c = f[-1] * ig % p
            s = len(f) - 1 - dg
            q[s] = c
            for j, b in enumerate(g):
                f[s + j] = (f[s + j] - c * b) % p
            trim(f)
        return trim(q), f

    def mod(self, f, g):
        return self.divmod(f, g)[1]

    def monic(self, f):
        if not f:
            return f
        return self.scal(self.inv(f[-1]), f)

    def gcd(self, f, g):
        while g:
            f, g = g, self.mod(f, g)
        return self.monic(f)

    def deriv(self, f):
        return trim([(i * f[i]) % self.p for i in range(1, len(f))])

    def compose(self, F, L):
        r = []
        for a in reversed(F):
            r = self.add(self.mul(r, L), [a] if a else [])
        return r

    def nullity(self, f):
        p = self.p
        n = len(f) - 1
        xp = self.mod([0] * p + [1], f)
        rows = []
        cur = [1]
        for i in range(n):
            row = (cur + [0] * n)[:n]
            row[i] = (row[i] - 1) % p
            rows.append(row)
            cur = self.mod(self.mul(cur, xp), f)
        return n - self.rank(rows, n)

    def rank(self, rows, n):
        p = self.p
        rows = [r[:] for r in rows]
        rk = 0
        for col in range(n):
            piv = None
            for r in range(rk, len(rows)):
                if rows[r][col]:
                    piv = r
                    break
            if piv is None:
                continue
            rows[rk], rows[piv] = rows[piv], rows[rk]
            iv = self.inv(rows[rk][col])
            rows[rk] = [(x * iv) % p for x in rows[rk]]
            for r in range(len(rows)):
                if r != rk and rows[r][col]:
                    c = rows[r][col]
                    rows[r] = [(x - c * y) % p for x, y in zip(rows[r], rows[rk])]
            rk += 1
        return rk

    def det(self, M):
        p = self.p
        M = [r[:] for r in M]
        n = len(M)
        d = 1
        for col in range(n):
            piv = None
            for r in range(col, n):
                if M[r][col]:
                    piv = r
                    break
            if piv is None:
                return 0
            if piv != col:
                M[col], M[piv] = M[piv], M[col]
                d = -d
            d = d * M[col][col] % p
            iv = self.inv(M[col][col])
            for r in range(col + 1, n):
                if M[r][col]:
                    c = M[r][col] * iv % p
                    M[r] = [(x - c * y) % p for x, y in zip(M[r], M[col])]
        return d % p

    def omega_par(self, f):
        f = self.monic(trim(f[:]))
        if len(f) <= 1:
            return 0
        df = self.deriv(f)
        if not df:
            g = [f[i] for i in range(0, len(f), self.p)]
            return self.omega_par(g)
        g = self.gcd(f, df)
        if len(g) == 1:
            return self.nullity(f) % 2
        u = self.divmod(f, g)[0]
        return (self.nullity(u) + self.omega_par(g)) % 2

    def lam(self, f):
        return -1 if self.omega_par(f) else 1

    def eta(self, a):
        a %= self.p
        if a == 0:
            return 0
        return 1 if pow(a, (self.p - 1) // 2, self.p) == 1 else -1

    def mult_matrix(self, G, m):
        n = len(m) - 1
        cols = []
        for i in range(n):
            c = self.mod(self.mul(G, [0] * i + [1]), m)
            cols.append((c + [0] * n)[:n])
        return [[cols[j][i] for j in range(n)] for i in range(n)]

    def res_monic(self, m, G):
        if len(m) <= 1:
            return 1
        return self.det(self.mult_matrix(self.mod(G, m), m))

    def charpoly(self, M):
        p = self.p
        n = len(M)
        H = [r[:] for r in M]
        for j in range(n - 2):
            piv = None
            for i in range(j + 1, n):
                if H[i][j]:
                    piv = i
                    break
            if piv is None:
                continue
            if piv != j + 1:
                H[piv], H[j + 1] = H[j + 1], H[piv]
                for r in range(n):
                    H[r][piv], H[r][j + 1] = H[r][j + 1], H[r][piv]
            iv = self.inv(H[j + 1][j])
            for i in range(j + 2, n):
                if H[i][j]:
                    c = H[i][j] * iv % p
                    H[i] = [(x - c * y) % p for x, y in zip(H[i], H[j + 1])]
                    for r in range(n):
                        H[r][j + 1] = (H[r][j + 1] + c * H[r][i]) % p
        P = [[1]]
        for k in range(1, n + 1):
            pk = self.mul([(-H[k - 1][k - 1]) % p, 1], P[k - 1])
            prod = 1
            for i in range(k - 1, 0, -1):
                prod = prod * H[i][i - 1] % p
                term = self.scal(prod * H[i - 1][k - 1] % p, P[i - 1])
                pk = self.sub(pk, term)
            P.append(pk)
        return P[n]
