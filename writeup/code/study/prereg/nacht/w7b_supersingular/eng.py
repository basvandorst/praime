import cmath, math
from fractions import Fraction

def deg(a):
    return a.bit_length() - 1

def pmod(a, m):
    dm = deg(m)
    while a and deg(a) >= dm:
        a ^= m << (deg(a) - dm)
    return a

def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r

def mulmod(a, b, m):
    return pmod(pmul(a, b), m)

def pgcd(a, b):
    while b:
        a, b = b, pmod(a, b)
    return a

def powmod(a, e, m):
    r = 1
    a = pmod(a, m)
    while e:
        if e & 1:
            r = mulmod(r, a, m)
        a = mulmod(a, a, m)
        e >>= 1
    return r

def irreducible(f):
    d = deg(f)
    if d < 1:
        return False
    x = 2
    for _ in range(d // 2):
        x = mulmod(x, x, f)
        if pgcd(x ^ 2, f) != 1:
            return False
    return True

def factor(m):
    out = {}
    f = 2
    while deg(m) > 0:
        if deg(f) * 2 > deg(m):
            out[m] = out.get(m, 0) + 1
            break
        if irreducible(f):
            while pmod(m, f) == 0:
                q, r = 0, m
                while r and deg(r) >= deg(f):
                    sh = deg(r) - deg(f)
                    q ^= 1 << sh
                    r ^= f << sh
                m = q
                out[f] = out.get(f, 0) + 1
        f += 1
    return out

def factor_int(n):
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out

def elem_order(x, m, group_order):
    o = group_order
    for p in factor_int(group_order):
        while o % p == 0 and powmod(x, o // p, m) == 1:
            o //= p
    return o

def component(P, a):
    m = 1
    for _ in range(a):
        m = pmul(m, P)
    d = deg(P)
    c = (1 << d) - 1
    u1 = 1 << (d * (a - 1))
    units = [r for r in range(1, 1 << deg(m)) if pgcd(r, m) == 1]
    g = None
    for r in units:
        w = powmod(r, u1, m)
        if elem_order(w, m, c) == c:
            g = w
            break
    if c == 1:
        g = 1
    ctab = {}
    x = 1
    for i in range(c):
        ctab[x] = i
        x = mulmod(x, g, m)
    ginv_pows = []
    gi = powmod(g, c - 1, m) if c > 1 else 1
    x = 1
    for i in range(c):
        ginv_pows.append(x)
        x = mulmod(x, gi, m)
    U = [r for r in units if powmod(r, u1, m) == 1]
    gens = []
    H = {1: ()}
    while len(H) < len(U):
        best = None
        for r in U:
            o = elem_order(r, m, u1)
            if best is not None and o <= best[1]:
                continue
            x = r
            ok = True
            for k in range(1, o):
                if x in H:
                    ok = False
                    break
                x = mulmod(x, r, m)
            if ok:
                best = (r, o)
        r, o = best
        gens.append(o)
        newH = {}
        for h, v in H.items():
            x = h
            for k in range(o):
                newH[x] = v + (k,)
                x = mulmod(x, r, m)
        H = newH
    ords = ([c] if c > 1 else []) + gens
    cpow = powmod(g, 0, m)
    inv_u1 = pow(u1, -1, c) if c > 1 else 0
    def log(r):
        r = pmod(r, m)
        out = []
        if c > 1:
            i = (ctab[powmod(r, u1, m)] * inv_u1) % c
            out.append(i)
            r = mulmod(r, ginv_pows[i], m)
        return tuple(out) + H[r]
    return m, ords, log

class Modulus:
    def __init__(self, M):
        self.M = M
        self.D = deg(M)
        self.fac = factor(M)
        self.comps = []
        self.ords = []
        for P, a in sorted(self.fac.items()):
            pm, ords, log = component(P, a)
            self.comps.append((P, a, pm, ords, log))
            self.ords += ords
        self.N = 1
        for o in self.ords:
            self.N = self.N * o // math.gcd(self.N, o)
        self.units = [r for r in range(1, 1 << self.D) if pgcd(r, M) == 1]
        self.logs = {}
        for r in self.units:
            v = ()
            for P, a, pm, ords, log in self.comps:
                v += log(r)
            self.logs[r] = v
        self.kernels = []
        for i, (P, a, pm, ords, log) in enumerate(self.comps):
            rest = 1
            for j, c in enumerate(self.comps):
                if j != i:
                    rest = pmul(rest, c[2])
            Pa1 = 1
            for _ in range(a - 1):
                Pa1 = pmul(Pa1, P)
            K = [r for r in self.units if pmod(r ^ 1, pmul(rest, Pa1)) == 0]
            self.kernels.append(K)

    def characters(self):
        out = []
        def rec(k, acc):
            if k == len(self.ords):
                out.append(tuple(acc))
                return
            for j in range(self.ords[k]):
                rec(k + 1, acc + [j])
        rec(0, [])
        return out

    def exps(self, ch):
        N = self.N
        coef = [ch[k] * (N // self.ords[k]) for k in range(len(ch))]
        g = N
        for c in coef:
            g = math.gcd(g, c)
        n = N // g
        e = {}
        for r in self.units:
            v = self.logs[r]
            e[r] = (sum(coef[k] * v[k] for k in range(len(v))) // g) % n
        return n, e

    def primitive(self, e):
        for K in self.kernels:
            if all(e[r] == 0 for r in K):
                return False
        return True

    def lpoly(self, n, e):
        c = [[0] * n for _ in range(self.D)]
        for r in self.units:
            c[deg(r)][e[r]] += 1
        return c

def lstar(c, n):
    out = []
    acc = [0] * n
    for k in range(len(c) - 1):
        acc = [acc[j] + c[k][j] for j in range(n)]
        out.append(list(acc))
    return out

def to_complex(v, n, b=1):
    return sum(x * cmath.exp(2j * math.pi * j * b / n) for j, x in enumerate(v))

PREC = 48
MODP = 1 << PREC

def v2(x):
    x %= MODP
    if x == 0:
        return PREC
    return (x & -x).bit_length() - 1

def mult_order2(n):
    if n == 1:
        return 1
    k, x = 1, 2 % n
    while x != 1:
        x = x * 2 % n
        k += 1
    return k

_IRR = {}
def irr_of_deg(f):
    if f in _IRR:
        return _IRR[f]
    for h in range(1 << f, 2 << f):
        if irreducible(h):
            _IRR[f] = h
            return h

def gf_pow(a, e, h):
    return powmod(a, e, h)

class Place:
    def __init__(self, n, choice=0):
        self.n = n
        k = 0
        n1 = n
        while n1 % 2 == 0:
            n1 //= 2
            k += 1
        self.k, self.n1 = k, n1
        self.e = (1 << (k - 1)) if k >= 1 else 1
        f = mult_order2(n1)
        self.f = f
        h = irr_of_deg(f) if f > 1 else 2
        self.h = h
        hl = [(h >> i) & 1 for i in range(f + 1)]
        self.hl = hl
        if n1 > 1:
            q = (1 << f) - 1
            gen = None
            for a in range(2, 1 << f):
                if elem_order(a, h, q) == q:
                    gen = a
                    break
            if gen is None:
                gen = 1
            prim = [b for b in range(1, n1) if math.gcd(b, n1) == 1]
            beta = gf_pow(gen, (q // n1) * prim[choice % len(prim)], h)
            z = self.wlift(beta)
            for _ in range(PREC + 2):
                z = self.wpow(z, 1 << f)
            self.z = z
        else:
            self.z = [1] + [0] * (f - 1)
        if k >= 1:
            e = self.e
            phi = [0] * (e + 1)
            phi[0] = 1
            phi[e] = 1
            E = [0] * (e + 1)
            for i, a in enumerate(phi):
                if a:
                    for j in range(i + 1):
                        E[j] += a * math.comb(i, j) * (-1) ** j
            if e % 2 == 1:
                E = [-x for x in E]
            self.E = [x % MODP for x in E]
        zp = [[1] + [0] * (self.f - 1)]
        for _ in range(n1 - 1):
            zp.append(self.wmul(zp[-1], self.z))
        yp = [[1] + [0] * (self.e - 1)]
        if k >= 1:
            for _ in range((1 << k) - 1):
                yp.append(self.pimul_int(yp[-1], [1, -1]))
        self.img = []
        for j in range(n):
            a = yp[j % (1 << k)] if k >= 1 else [1]
            b = zp[j % n1]
            self.img.append((a, b))

    def wlift(self, beta):
        return [(beta >> i) & 1 for i in range(self.f)]

    def wred(self, a):
        f = self.f
        a = list(a)
        hl = self.hl
        for i in range(len(a) - 1, f - 1, -1):
            c = a[i]
            if c:
                for j in range(f + 1):
                    a[i - f + j] -= c * hl[j]
        return [x % MODP for x in a[:f]] + [0] * max(0, f - len(a))

    def wmul(self, a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    r[i + j] += x * y
        return self.wred(r)

    def wpow(self, a, e):
        r = [1] + [0] * (self.f - 1)
        while e:
            if e & 1:
                r = self.wmul(r, a)
            a = self.wmul(a, a)
            e >>= 1
        return r

    def pimul_int(self, a, b):
        e = self.e
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        E = self.E
        for i in range(len(r) - 1, e - 1, -1):
            c = r[i]
            if c:
                for j in range(e + 1):
                    r[i - e + j] -= c * E[j]
        return [x % MODP for x in r[:e]] + [0] * max(0, e - len(r))

    def val(self, v):
        e, f = self.e, self.f
        acc = [[0] * f for _ in range(e)]
        for j, cnt in enumerate(v):
            if cnt == 0:
                continue
            a, b = self.img[j]
            for i in range(e):
                ai = a[i] if i < len(a) else 0
                if ai:
                    row = acc[i]
                    for l in range(f):
                        row[l] += cnt * ai * b[l]
        best = None
        for i in range(e):
            w = min(v2(x) for x in acc[i])
            if w >= PREC - 6:
                continue
            val = Fraction(w) + Fraction(i, e)
            if best is None or val < best:
                best = val
        return best

def newton(points):
    pts = [(k, v) for k, v in points if v is not None]
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (y2 - y1) * (p[0] - x1) >= (p[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(p)
    slopes = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        s = Fraction(y2 - y1) / (x2 - x1)
        slopes += [s] * (x2 - x1)
    return slopes

def np_char(ls, place):
    pts = [(k, place.val(v)) for k, v in enumerate(ls)]
    return newton(pts)

def roots(c):
    while len(c) > 1 and abs(c[-1]) < 1e-12:
        c = c[:-1]
    d = len(c) - 1
    if d == 0:
        return []
    z = [0.9 * cmath.exp(1j * (0.4 + 2 * math.pi * k / d)) for k in range(d)]
    for it in range(5000):
        mv = 0
        for k in range(d):
            pv = c[d]
            for i in range(d - 1, -1, -1):
                pv = pv * z[k] + c[i]
            den = c[d]
            for j in range(d):
                if j != k:
                    den *= (z[k] - z[j])
            dz = pv / den
            z[k] -= dz
            mv = max(mv, abs(dz))
        if mv < 1e-15:
            break
    return z

def torsion_order(w, Mmax, tol=1e-8):
    w = w / abs(w)
    a = 1 + 0j
    for m in range(1, Mmax + 1):
        a *= w
        if abs(a - 1) < tol:
            return m
    return 0

def numeric_torsion(ls, n):
    c = [to_complex(v, n) for v in ls]
    zs = roots(c)
    out = []
    for z in zs:
        al = 1 / z
        out.append(torsion_order(al / math.sqrt(2), 4000))
    return out
