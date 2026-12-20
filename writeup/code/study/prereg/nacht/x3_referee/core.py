from fq import *


class Comp:
    def __init__(self, K, L, irr):
        self.K, self.L = K, L
        self.d = deg(L)
        dL = pderiv(L)
        assert dL
        self.A = psqrt(K, dL)
        self.a = deg(self.A)
        self.R = charpoly_mult(K, L, self.A) if self.a > 0 else [1]
        self.fac = factor(K, self.R, irr) if self.a > 0 else []
        afac = factor(K, self.A, irr) if self.a > 0 else []
        self.info = []
        for p, mu in self.fac:
            pts = []
            for al, m in afac:
                if pmod(K, compose(K, p, L), al):
                    continue
                j = 1
                while not pmod(K, hasse(L, j), al):
                    j += 1
                assert j == 2 * m + 1 or (j % 2 == 0 and j <= 2 * m)
                pts.append((deg(al) // deg(p), j, m))
            wild_pts = sum(c for c, j, m in pts if j % 2 == 0)
            one_e2 = wild_pts == 1 and any(j == 2 for c, j, m in pts if j % 2 == 0)
            self.info.append(dict(pi=p, mu=mu, pts=pts, wild=wild_pts > 0, one_e2=one_e2))

    def coprime(self, F):
        return deg(pgcd(self.K, F, self.R)) == 0 if self.a > 0 else True

    def eps(self, F):
        K = self.K
        lf = lam(K, F)
        return lam(K, compose(K, F, self.L)) * (lf if self.d % 2 else 1)

    def modulus(self, exps):
        m = [1]
        for inf, e in zip(self.info, exps):
            m = pmul(self.K, m, ppow(self.K, inf['pi'], e))
        return m

    def datavec(self, F, mod, use_s=True):
        K = self.K
        k = deg(F)
        v = k % 2
        sh = 1
        if use_s:
            v |= F[k - 1] << sh
            sh += K.r
        dm = deg(mod)
        if dm > 0:
            inv = pinvmod(K, pmod(K, F, mod), mod)
            G = pmod(K, pmul(K, pderiv(F), inv), mod)
            v |= vec_bits(K, G, dm) << sh
        return v


def consistent(rows):
    piv = {}
    for v, e in rows:
        x = (v << 1) | (1 if e < 0 else 0)
        while x:
            h = x.bit_length() - 1
            if h in piv:
                x ^= piv[h]
            else:
                if h == 0:
                    return False
                piv[h] = x
                break
    return True


def sample_F(C, rng, n, kmax):
    out = []
    while len(out) < n:
        k = rng.randint(1, kmax)
        F = rand_poly(C.K, rng, k)
        if C.coprime(F):
            out.append(F)
    return out
