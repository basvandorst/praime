"""Own F_q arithmetic and exact character sums in Z[omega_p]. No floats anywhere."""
from itertools import product

CONWAY = {(2,1):[1,1],(2,2):[1,1,1],(3,1):[1,1],(3,2):[2,2,1],(5,1):[1,1],
          (5,2):[2,4,1],(7,1):[1,1],(9,1):None,(11,1):[1,1],(13,1):[1,1]}
# irreducible poly coeffs (low->high) for F_{p^e}, monic degree e
IRRED = {(2,2):[1,1,1], (3,2):[1,0,1], (5,2):[2,0,1], (2,3):[1,1,0,1]}

class GF:
    """F_q, q = p^e. Elements are ints 0..q-1 encoding base-p digit vectors."""
    def __init__(self, p, e):
        self.p, self.e, self.q = p, e, p**e
        if e == 1:
            self.mul = lambda a, b: (a*b) % p
            self.add = lambda a, b: (a+b) % p
            self.trace = lambda a: a % p
        else:
            f = IRRED[(p, e)]
            assert len(f) == e+1 and f[-1] == 1
            def tovec(a):
                v=[]
                for _ in range(e): v.append(a % p); a //= p
                return v
            def toint(v):
                s=0
                for i in reversed(range(e)): s = s*p + v[i]
                return s
            def mulv(a, b):
                A, B = tovec(a), tovec(b)
                r=[0]*(2*e-1)
                for i in range(e):
                    for j in range(e): r[i+j]=(r[i+j]+A[i]*B[j]) % p
                for d in range(2*e-2, e-1, -1):   # reduce
                    c=r[d]
                    if c:
                        r[d]=0
                        for i in range(e): r[d-e+i]=(r[d-e+i]-c*f[i]) % p
                return toint(r[:e])
            self.mul = mulv
            self.add = lambda a, b: toint([(x+y) % p for x, y in zip(tovec(a), tovec(b))])
            # trace: sum of a^(p^i)
            def tr(a):
                s, x = 0, a
                for _ in range(e):
                    s = self.add(s, x)
                    y = x
                    for _ in range(p-1): y = self.mul(y, x)   # x^p
                    x = y
                v=[]; t=s
                for _ in range(e): v.append(t % p); t //= p
                assert all(c == 0 for c in v[1:]), (a, s)
                return v[0]
            self.trace = tr
        try:
            self.inv2 = self._inv(self.two())
        except ZeroDivisionError:
            self.inv2 = None   # characteristic 2
    def _fromint(self, k):
        s = 0
        for _ in range(k): s = self.add(s, 1)
        return s
    def _inv(self, a):
        for x in range(self.q):
            if self.mul(a, x) == 1: return x
        raise ZeroDivisionError
    def two(self):
        return 2 % self.p if self.e == 1 else self._fromint(2)
    def neg(self, a):
        return self.add(0, (self.p - 1) and self.scal(a, self.p - 1))
    def scal(self, a, k):
        s = 0
        for _ in range(k % self.p): s = self.add(s, a)
        return s
    def sub(self, a, b):
        return self.add(a, self.scal(b, self.p - 1))

def theta_vals(F, n):
    """theta_n(b) = c_{n+1}, for every b in F^n. Returns dict b-tuple -> field elt."""
    out = {}
    for b in product(range(F.q), repeat=n):
        c = [0]*(n+2); c[0] = 1
        for k in range(1, n+2):
            s = 0
            for i in range(1, min(k, n)+1):
                s = F.add(s, F.mul(b[i-1], c[k-i]))
            c[k] = F.scal(s, F.p - 1)        # = -s
        out[b] = c[n+1]
    return out

# --- exact Z[omega_p] as integer count vectors, canonical basis 1,w,...,w^{p-2} ---
def canon(vec, p):
    last = vec[p-1]
    return tuple(vec[i] - last for i in range(p-1))
def zeros(p): return [0]*p
def mulz(u, v, p):
    """product of two canonical vectors (as Z[w]/Phi_p)"""
    r = [0]*(2*p-2)
    for i, a in enumerate(u):
        if a:
            for j, bb in enumerate(v):
                if bb: r[i+j] += a*bb
    full = [0]*p
    for d, c in enumerate(r):
        if c: full[d % p] += c if d < p else 0
    # handle d >= p by reducing exponents mod p
    full = [0]*p
    for d, c in enumerate(r): full[d % p] += c
    return canon(full, p)
def conj(u, p):
    full = [0]*p
    for i, a in enumerate(u): full[(-i) % p] += a
    return canon(full, p)
