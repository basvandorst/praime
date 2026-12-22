#!/usr/bin/env python3
"""Round 204: the integrality engine at its smallest.

  r204.py A   Stepanov's auxiliary polynomial for y^2 = f(x) over F_p (d = 3, 5)
  r204.py B   lemniscate numbers A_n = sl^(n)(0), n <= 2001: Chebyshev inequality at the inert primes
  r204.py C   registered candidate sequences of the lemniscatic lattice (round204.txt)

Output: writeup/data/study/r204_A.json, r204_B.json, r204_C.json.
Run: (ulimit -v 900000; timeout 1500 nice python3 r204.py A)
"""
import sys, json, math, os, time
import numpy as np
import gmpy2
from gmpy2 import mpz, mpq

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'study')

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]

# ---------------------------------------------------------------- part A
def choose_f(p, d):
    """f = x^d + x + c, smallest c >= 1 with f squarefree mod p and f(0) != 0."""
    import sympy
    x = sympy.symbols('x')
    for c in range(1, 50):
        f = sympy.Poly(x ** d + x + c, x, modulus=p)
        if sympy.gcd(f, f.diff(x)).degree() == 0:
            co = [0] * (d + 1); co[0] = c; co[1] = 1; co[d] = 1
            return co
    raise ValueError

def counts(p, f):
    """(N_plus, N_zero, N_minus): x in F_p with f(x) a nonzero square, zero, a nonsquare (Euler criterion)."""
    x = np.arange(p, dtype=np.int64); v = np.zeros(p, dtype=np.int64)
    for c in reversed(f): v = (v * x + c) % p
    e = np.array([pow(int(t), (p - 1) // 2, p) for t in v])
    return int((e == 1).sum()), int((e == 0).sum()), int((e == p - 1).sum())

def J_count(p, d, m):
    """Smallest J with (unknowns 2AJ) > (equations), A = (p-d)/2."""
    A = (p - d) // 2
    J = 1
    while True:
        E = sum(A + l * (d - 1) + J - 1 for l in range(m))
        if 2 * A * J > E: return J, 2 * A * J, E
        J += 1

def D_bound(p, d, m, J):
    """Upper bound for deg R, R = f^m sum_{j<J} (r_j + s_j f^((p-1)/2)) x^(pj), deg r_j, s_j <= A-1."""
    A = (p - d) // 2
    return d * m + (A - 1) + d * (p - 1) // 2 + p * (J - 1)

def stepanov_matrix(p, f, m, J, sign):
    """Rows: coefficients of sum_j (r_j^(l) + sign*s_j^(l)) x^j, l = 0..m-1; columns: (j, r|s, e)."""
    d = len(f) - 1; A = (p - d) // 2
    fp = [(i * f[i]) % p for i in range(1, d + 1)]
    inv2 = (p + 1) // 2
    Pr = np.eye(A, dtype=np.int64); Ps = np.eye(A, dtype=np.int64)
    blocks = []
    for l in range(m):
        W = Pr.shape[1]
        blk = np.zeros((W + J - 1, 2 * A * J), dtype=np.int64)
        for j in range(J):
            blk[j:j + W, 2 * A * j:2 * A * j + A] = Pr.T
            blk[j:j + W, 2 * A * j + A:2 * A * (j + 1)] = (sign * Ps.T) % p
        blocks.append(blk)
        if l == m - 1: break
        def step(P, k):
            # P -> k f' P + f P'   (row-wise polynomials, low to high)
            Wn = P.shape[1] + d - 1
            out = np.zeros((P.shape[0], Wn), dtype=np.int64)
            for i, c in enumerate(fp):
                if c: out[:, i:i + P.shape[1]] += (k * c) % p * P
            dP = P[:, 1:] * np.arange(1, P.shape[1], dtype=np.int64) % p
            for i, c in enumerate(f):
                if c: out[:, i:i + dP.shape[1]] += c * dP
            return out % p
        Pr = step(Pr, (m - l) % p)
        Ps = step(Ps, (m - l - inv2) % p)      # (m - l) - 1/2
    return np.vstack(blocks)

def rref_null(M, p):
    """Rank and one kernel vector (or None) of M over F_p (forward elimination, back-substitution)."""
    M = M.copy() % p
    rows, cols = M.shape
    piv = []; r = 0
    for c in range(cols):
        if r == rows: break
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0: continue
        i = r + int(nz[0])
        if i != r: M[[r, i]] = M[[i, r]]
        M[r, c:] = M[r, c:] * pow(int(M[r, c]), -1, p) % p
        idx = r + 1 + np.nonzero(M[r + 1:, c])[0]
        if idx.size:
            M[idx, c:] = (M[idx, c:] - np.outer(M[idx, c], M[r, c:])) % p
        piv.append(c); r += 1
    rank = r
    if rank == cols: return rank, None
    pset = set(piv)
    fc = next(c for c in range(cols) if c not in pset)
    v = np.zeros(cols, dtype=np.int64); v[fc] = 1
    for i in range(rank - 1, -1, -1):
        c = piv[i]
        if c > fc: continue
        v[c] = (-int((M[i, c + 1:fc + 1] * v[c + 1:fc + 1] % p).sum())) % p
    return rank, v

def part_A():
    t0 = time.time()
    out = {'table': [], 'curves': [], 'linear_algebra': [], 'solutions': []}
    # (1) counting table, all primes 100..2000
    for d in (3, 5):
        for p in primes_upto(2000):
            if p < 100: continue
            f = choose_f(p, d)
            Np, N0, Nm = counts(p, f)
            best = None
            for m in range(1, int(4 * p ** 0.5) + 1):
                J, U, E = J_count(p, d, m)
                D = D_bound(p, d, m, J)
                b = D // m
                if best is None or b < best[3]: best = (m, J, D, b)
            weil = math.floor((p + (d - 1) * math.sqrt(p)) / 2)   # bound for N_plus (+N_0 adds at most d)
            out['table'].append(dict(d=d, p=p, f=f, m=best[0], J=best[1], D=best[2], bound=best[3],
                                     Nplus=Np, Nzero=N0, Nminus=Nm, weil=weil,
                                     c_step=(best[3] - p / 2) / math.sqrt(p),
                                     c_true_plus=(Np + N0 - p / 2) / math.sqrt(p),
                                     c_true_minus=(Nm + N0 - p / 2) / math.sqrt(p)))
    # (2) trade-off curves from the count
    for d in (3, 5):
        for p in (101, 499, 1999):
            cur = []
            for m in range(1, int(4 * p ** 0.5) + 1):
                J, U, E = J_count(p, d, m)
                D = D_bound(p, d, m, J)
                cur.append([m, J, D, D // m, round(p / 2 + d * m / 2 + (d - 1) * p / (2 * m), 1)])   # last: the two-term model
            out['curves'].append(dict(d=d, p=p, rows=cur))
    # (3) linear algebra: kernel at the counted J, and the smallest J with a kernel
    def la(p, d, m, sign, keep=False):
        """Rank at the counted J, and the kernel vector of smallest degree of R.
        Column (j, r, e) carries the monomial of degree dm + e + pj, column (j, s, e) the degree
        dm + e + d(p-1)/2 + pj; these degrees are pairwise distinct (e < A), so with the columns sorted
        by degree the first free column gives the minimum of deg R over the whole kernel."""
        f = choose_f(p, d)
        Jc, U, E = J_count(p, d, m)
        A = (p - d) // 2
        M = stepanov_matrix(p, f, m, Jc, sign)
        degs = np.zeros(U, dtype=np.int64)
        for j in range(Jc):
            degs[2 * A * j:2 * A * j + A] = d * m + np.arange(A) + p * j
            degs[2 * A * j + A:2 * A * (j + 1)] = d * m + np.arange(A) + d * (p - 1) // 2 + p * j
        assert len(set(degs.tolist())) == U
        order = np.argsort(degs)
        rank, w = rref_null(M[:, order], p)
        vec = np.zeros(U, dtype=np.int64); vec[order] = w
        assert vec.any() and not (M @ vec % p).any()
        Dmin = int(degs[np.nonzero(vec)[0]].max())
        Np, N0, Nm = counts(p, f)
        res = dict(p=p, d=d, m=m, sign=sign, J_count=Jc, unknowns=U, equations=E, rank=int(rank),
                   extra=int(rank - m * (A + Jc - 1)), D_count=D_bound(p, d, m, Jc),
                   bound_count=D_bound(p, d, m, Jc) // m, D_min=Dmin, bound_min=Dmin // m,
                   true=(Np if sign == 1 else Nm) + N0)   # R vanishes where f^((p-1)/2) = sign and at the roots of f
        if keep:
            out['solutions'].append(dict(p=p, d=d, m=m, sign=sign, f=f, J=Jc, A=A, vec=[int(t) for t in vec], D=Dmin))
        return res
    for d in (3, 5):
        for p in (101, 127, 151, 199):
            row = [t for t in out['table'] if t['p'] == p and t['d'] == d][0]
            for sign in ((1, -1) if p == 101 else (1,)):
                out['linear_algebra'].append(la(p, d, row['m'], sign, keep=(p == 101)))
            print('LA', d, p, round(time.time() - t0, 1), flush=True)
    for d in (3, 5):
        for m in range(1, 21):
            r = la(101, d, m, 1); r['curve'] = True
            out['linear_algebra'].append(r)
        print('curve', d, round(time.time() - t0, 1), flush=True)
    json.dump(out, open(os.path.join(DATA, 'r204_A.json'), 'w'))
    print('A done', round(time.time() - t0, 1))

# ---------------------------------------------------------------- part B
def lemniscate_numbers(N):
    """A_n = sl^(n)(0) for n = 1 mod 4, n <= N, from sl'' = -2 sl^3 (EGF convolutions, exact integers)."""
    K = (N - 1) // 4
    a = [mpz(1)]; U = []; W = []
    for k in range(K):
        n2 = 4 * k + 2
        U.append(sum(gmpy2.bincoef(n2, 4 * i + 1) * a[i] * a[k - i] for i in range(k + 1)))
        n3 = 4 * k + 3
        W.append(sum(gmpy2.bincoef(n3, 4 * i + 2) * U[i] * a[k - i] for i in range(k + 1)))
        a.append(-2 * W[k])
    return {4 * k + 1: a[k] for k in range(K + 1)}

def mplog(x):
    """log of a positive mpz/mpq as a float."""
    x = mpq(x)
    return float(gmpy2.log(gmpy2.mpfr(x.numerator)) - gmpy2.log(gmpy2.mpfr(x.denominator)))

class SmallFactors:
    """Valuations at all primes < 10^6 through gcds with prime products."""
    def __init__(self, lim=10 ** 6, split=10 ** 4):
        self.pr = primes_upto(lim)
        self.lo = [p for p in self.pr if p < split]; self.hi = [p for p in self.pr if p >= split]
        self.Phi = gmpy2.mpz(1)
        prods = [mpz(p) for p in self.hi]
        while len(prods) > 1:
            prods = [prods[i] * prods[i + 1] if i + 1 < len(prods) else prods[i] for i in range(0, len(prods), 2)]
        self.Phi = prods[0]
    def val(self, x):
        """dict p -> v_p(x) for primes < 10^6 (x a nonzero rational), and the cofactor of the numerator."""
        x = mpq(x); out = {}
        num = abs(x.numerator); den = x.denominator
        for p in self.lo:
            if num % p == 0:
                num, e = gmpy2.remove(num, p); out[p] = int(e)
            if den % p == 0:
                den, e = gmpy2.remove(den, p); out[p] = -int(e)
        g = gmpy2.gcd(num, self.Phi)
        if g > 1:
            for p in self.hi:
                if g % p == 0:
                    num, e = gmpy2.remove(num, p); out[p] = int(e)
        g = gmpy2.gcd(den, self.Phi)
        if g > 1:
            for p in self.hi:
                if g % p == 0:
                    den, e = gmpy2.remove(den, p); out[p] = -int(e)
        return out, num, den

def part_B():
    import mpmath
    t0 = time.time()
    varpi = mpmath.gamma(0.25) ** 2 / (2 * mpmath.sqrt(2 * mpmath.pi))
    R = float(varpi / mpmath.sqrt(2)); logR = math.log(R)
    N = 2001
    A = lemniscate_numbers(N)
    print('A_n done', round(time.time() - t0, 1), flush=True)
    sf = SmallFactors()
    rows = []
    exact_all = 0; viol = 0
    for n in range(5, N + 1, 4):
        v, cof, _ = sf.val(A[n])
        L = mplog(abs(A[n]))
        r = dict(n=n, logA=L, v2=v.get(2, 0))
        S3 = S3pred = T = S3gt = S1 = 0.0; theta = M3 = M3s = 0.0
        exc = []; p1 = []; p3big = []
        for p in sf.pr:
            if p % 4 == 3 and p <= n:
                fl = (n * p) // (p * p - 1); lp = math.log(p)
                vp = v.get(p, 0)
                if vp < fl: viol += 1
                if vp != fl: exc.append([p, vp - fl])
                S3 += vp * lp; S3pred += fl * lp; T += n * p / (p * p - 1) * lp
                theta += lp; M3 += lp / p; M3s += p * lp / (p * p - 1)
            elif p > n: break
        for p, e in v.items():
            if p % 4 == 3 and p > n: S3gt += e * math.log(p); p3big.append([p, e])
            if p % 4 == 1: S1 += e * math.log(p); p1.append([p, e])
        r.update(S3=S3, S3pred=S3pred, T=T, S3gt=S3gt, S1=S1, excess=exc, p1=p1, p3big=p3big,
                 theta3=theta, M3=M3, M3star=M3s, logcof=mplog(cof), cof_bits=int(cof.bit_length()),
                 ratio=math.exp(L + (n + 1) * logR - math.lgamma(n + 1) - math.log(4)),
                 deficit=L - S3, rho=S3 / L)
        # bounds for M3star
        r['B_exact'] = (L + theta) / n                        # from the exact A_n
        r['B_exact_v2'] = (L - r['v2'] * math.log(2) + theta) / n
        r['B_closed'] = math.log(n) - 1 - logR + (theta + 0.5 * math.log(2 * math.pi * n) + math.log(4.07 / R) + 1 / (12 * n)) / n
        r['B_uncond'] = math.log(n) - 1 - logR + 2 * math.log(2) + (0.5 * math.log(2 * math.pi * n) + math.log(4.07 / R) + 1 / (12 * n)) / n
        s2 = bin(n).count('1')
        r['B_factorial'] = (math.lgamma(n + 1) - (n - s2) * math.log(2) + theta) / n   # n!/2^v2, bound for M3
        rows.append(r)
    out = dict(R=R, N=N, violations=viol, rows=rows)
    json.dump(out, open(os.path.join(DATA, 'r204_B.json'), 'w'))
    print('violations of v_p >= floor(np/(p^2-1)):', viol)
    print('max |ratio - 1| for n >= 9:', max(abs(r['ratio'] - 1) for r in rows if r['n'] >= 9), 'max ratio', max(r['ratio'] for r in rows))
    print('B done', round(time.time() - t0, 1))

# ---------------------------------------------------------------- part C
def s_mul(a, b, N):
    out = [mpq(0)] * (N + 1)
    nb = [(j, y) for j, y in enumerate(b) if y != 0]
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in nb:
            if i + j > N: break
            out[i + j] += x * y
    return out

def s_pow(g, alpha, N):
    """g^alpha for g[0] = 1: n h_n = sum_{k=1..n} (alpha k - (n - k)) g_k h_{n-k}."""
    assert g[0] == 1
    h = [mpq(0)] * (N + 1); h[0] = mpq(1)
    nz = [k for k in range(1, N + 1) if g[k] != 0]
    for n in range(1, N + 1):
        acc = mpq(0)
        for k in nz:
            if k > n: break
            if h[n - k] != 0: acc += (alpha * k - (n - k)) * g[k] * h[n - k]
        h[n] = acc / n
    return h

def s_exp(L, N):
    assert L[0] == 0
    E = [mpq(0)] * (N + 1); E[0] = mpq(1)
    nz = [k for k in range(1, N + 1) if L[k] != 0]
    for n in range(1, N + 1):
        acc = mpq(0)
        for k in nz:
            if k > n: break
            if E[n - k] != 0: acc += k * L[k] * E[n - k]
        E[n] = acc / n
    return E

def candidate_series(N):
    """Coefficient lists (index = exponent, length N + 1) of the registered candidates; 'var' = z or t."""
    Aint = lemniscate_numbers(N + 5)
    M = N + 4
    sl = [mpq(0)] * (M + 2)
    for n, a in Aint.items():
        if n <= M + 1: sl[n] = mpq(a, gmpy2.fac(n))
    u = sl[1:]                                  # sl/z, length M + 1
    one = [mpq(0)] * (M + 1); one[0] = mpq(1)
    C = {}
    C['C0 sl'] = sl[:N + 1]
    sl2 = s_mul(sl[:M + 1], sl[:M + 1], M); C['C1 sl^2'] = sl2[:N + 1]
    C['C2 sl^3'] = s_mul(sl2, sl[:M + 1], M)[:N + 1]
    num = [one[i] - sl2[i] for i in range(M + 1)]; den = [one[i] + sl2[i] for i in range(M + 1)]
    C['C3 cl'] = s_mul(s_pow(num, mpq(1, 2), M), s_pow(den, mpq(-1, 2), M), M)[:N + 1]
    w2 = s_pow(u, mpq(-2), M)                   # (z/sl)^2 = z^2 wp
    q = w2[2:] + [mpq(0), mpq(0)]               # wp - z^-2 (exact to degree M - 2)
    C['C4 wp-1/z^2'] = q[:N + 1]
    L = [mpq(0)] * (M + 1)
    for k in range(0, M - 1):
        if q[k] != 0: L[k + 2] = -q[k] / ((k + 1) * (k + 2))
    sz = s_exp(L, M)                            # sigma/z
    C['C5 sigma'] = ([mpq(0)] + sz)[:N + 1]
    sig2 = s_mul(sz, s_pow(u, mpq(-1), M), M)   # sigma/sl
    C['C6 sigma_2'] = sig2[:N + 1]
    C['C7 sigma^2 wp'] = s_mul(sig2, sig2, M)[:N + 1]
    z2 = [mpq(0)] * (M + 1); z2[2] = mpq(1)
    C['C8 sigma_1'] = s_mul(sz, s_pow([w2[i] - z2[i] for i in range(M + 1)], mpq(1, 2), M), M)[:N + 1]
    # coordinate t: Z = arcsl(t) = sum binom(2k,k) 4^-k t^(4k+1)/(4k+1)
    Zt = [mpq(0)] * (M + 1)                     # Z/t
    for k in range(M // 4 + 1):
        Zt[4 * k] = mpq(gmpy2.bincoef(2 * k, k), mpz(4) ** k * (4 * k + 1))
    Z4 = s_mul(s_mul(Zt, Zt, M), s_mul(Zt, Zt, M), M)      # (Z/t)^4; Z^4 = t^4 (Z/t)^4
    # sigma(Z)/Z = sum_k sz[4k] Z^(4k): Horner in Z^4
    ks = [k for k in range(0, M + 1, 4)]
    acc = [mpq(0)] * (M + 1)
    for k in reversed(ks):
        # acc <- acc * Z^4 + sz[k]
        prod = s_mul(acc, Z4, M)
        acc = [mpq(0)] * 4 + prod[:M - 3]
        acc[0] += sz[k]
    assert all(sz[i] == 0 for i in range(M + 1) if i % 4)
    sg_t_over_t = s_mul(acc, Zt, M)             # sigma(arcsl t)/t
    C['C9 sigma(arcsl t)'] = ([mpq(0)] + sg_t_over_t)[:N + 1]
    C['C10 (sigma(arcsl t)/t)^2'] = s_mul(sg_t_over_t, sg_t_over_t, M)[:N + 1]
    return C

def part_C():
    t0 = time.time()
    N = 404
    C = candidate_series(N)
    print('series done', round(time.time() - t0, 1), flush=True)
    sf = SmallFactors()
    out = {'N': N, 'candidates': {}}
    for name, co in C.items():
        res = []
        for n0 in (101, 201, 401):
            n = next(k for k in range(n0, N + 1) if co[k] != 0)
            V = co[n] * gmpy2.fac(n)
            v, _, _ = sf.val(V)
            size = mplog(abs(V))
            S = T = 0.0; fr = []
            for p in sf.pr:
                if p > n: break
                if p % 4 == 3:
                    full = n * p / (p * p - 1)
                    S += v.get(p, 0) * math.log(p); T += full * math.log(p)
                    if full >= 1: fr.append(v.get(p, 0) / full)
            res.append(dict(n=n, logV=size, S=S, T=T, rho=S / size, F=S / T,
                            G=size / (0.5 * math.lgamma(n + 1)), v2=v.get(2, 0), v3=v.get(3, 0), full3=3 * n / 8,
                            v7=v.get(7, 0), full7=7 * n / 48, min_frac=min(fr), integral=bool(V.denominator == 1),
                            neg_inert=[[p, e] for p, e in v.items() if p % 4 == 3 and e < 0],
                            den_primes=sorted(p for p, e in v.items() if e < 0)[:12]))
        r2, r3 = res[1]['rho'], res[2]['rho']
        out['candidates'][name] = dict(rows=res, beats_half=bool(r3 >= 0.6 and r3 >= r2))
        print(name, [(r['n'], round(r['rho'], 3), round(r['F'], 3), round(r['G'], 3)) for r in res],
              out['candidates'][name]['beats_half'], flush=True)
    json.dump(out, open(os.path.join(DATA, 'r204_C.json'), 'w'))
    print('C done', round(time.time() - t0, 1))

if __name__ == '__main__':
    part = sys.argv[1]
    if part == 'A': part_A()
    elif part == 'B':
        part_B()
    elif part == 'C':
        part_C()
