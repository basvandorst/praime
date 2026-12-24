# Two-input principle for the F_q[t] Legendre matrix (fork, 24 Dec 2026).
# Pi(n,d) = sum over monic squarefree g of degree d of [S_g(n)^2 - I_n(g)],  S_g(n) = sum over monic irreducible f of degree n of (f/g).
# Exact identity (odd prime n):  n S_g(n) = N_n(g) - N_1(g),  N_m(g) = -eps_d - sum_j alpha_j(g)^m  (explicit formula; trivial zero and
#   degree-1 prime powers cancel exactly),  alpha_j = inverse roots of the completed L-polynomial P_g(u) of degree 2G, G = floor((d-1)/2).
# Two-input prediction: replace the family average of (q^{1/2} tr U - q^{n/2} tr U^n)^2 by its Haar USp(2G) value.
# Exact Pi via point counts: N_m(g) = s^m sum_{x in F_{q^m}} eta_m(g(x)), s = (-1)^{((q-1)/2) d}; Newton identities + functional equation.
import sys, math, itertools, time, numpy as np

def irreducible_poly(q, m):
    """A monic irreducible of degree m over F_q (coefficients low->high), by brute force."""
    if m == 1: return [0, 1]
    for tail in itertools.product(range(q), repeat=m):
        f = list(tail) + [1]
        if f[0] == 0: continue
        if not has_factor(f, q): return f
    raise RuntimeError
def pmod(a, b, q):
    a = list(a)
    while len(a) >= len(b) and any(a):
        if a[-1] == 0: a.pop(); continue
        c = a[-1] * pow(b[-1], q - 2, q) % q; s = len(a) - len(b)
        for i in range(len(b)): a[s + i] = (a[s + i] - c * b[i]) % q
        a.pop()
    while a and a[-1] == 0: a.pop()
    return a
def has_factor(f, q):
    m = len(f) - 1
    for e in range(1, m // 2 + 1):
        for tail in itertools.product(range(q), repeat=e):
            g = list(tail) + [1]
            if not pmod(f, g, q): return True
    return False

class Ext:
    """F_{q^m} as integers 0..q^m-1 (base-q digits = coefficients), with add/mul tables and the quadratic character."""
    def __init__(self, q, m):
        self.q, self.m, self.Q = q, m, q ** m
        mod = irreducible_poly(q, m)
        Q = self.Q
        digits = np.array([[ (i // q ** k) % q for k in range(m)] for i in range(Q)], dtype=np.int64)  # (Q, m)
        self.add = ((digits[:, None, :] + digits[None, :, :]) % q).dot(q ** np.arange(m)).astype(np.int32)
        # multiplication: polynomial product reduced mod `mod`
        mul = np.zeros((Q, Q), dtype=np.int32)
        pw = [digits.dot(q ** np.arange(m))]  # not used
        # compute x^k for k < 2m-1 reduced
        red = []  # red[k] = digits of y^k mod `mod` as vector length m
        cur = [1] + [0] * (m - 1)
        for k in range(2 * m - 1):
            red.append(list(cur))
            # multiply cur by y
            carry = cur[-1]; cur = [0] + cur[:-1]
            for i in range(m): cur[i] = (cur[i] - carry * mod[i]) % q
        red = np.array(red, dtype=np.int64)  # (2m-1, m)
        # product digits: conv of digits
        for a in range(Q):
            da = digits[a]
            conv = np.zeros((Q, 2 * m - 1), dtype=np.int64)
            for i in range(m):
                if da[i]: conv[:, i:i + m] += da[i] * digits
            resd = (conv.dot(red)) % q  # (Q, m)
            mul[a] = resd.dot(q ** np.arange(m))
        self.mul = mul
        sq = set(int(mul[i, i]) for i in range(1, Q))
        eta = np.zeros(Q, dtype=np.int64)
        for y in range(1, Q): eta[y] = 1 if y in sq else -1
        self.eta = eta

def squarefree_monics(q, d):
    """All monic squarefree polynomials of degree d over F_q as an int8 array (N, d+1), low->high."""
    if d == 0: return np.ones((1, 1), dtype=np.int8)
    allc = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int8)
    keep = np.ones(len(allc), dtype=bool)
    for i, tail in enumerate(allc):
        g = [int(c) for c in tail] + [1]
        dg = [(k * g[k]) % q for k in range(1, d + 1)]
        while dg and dg[-1] == 0: dg.pop()
        # gcd(g, g')
        a, b = g, dg
        while b:
            a, b = b, pmod(a, b, q)
        if len(a) > 1: keep[i] = False
    out = np.concatenate([allc[keep], np.ones((keep.sum(), 1), dtype=np.int8)], axis=1)
    return out

def point_sums(C, ext):
    """t_m(g) = sum_{x in F_{q^m}} eta_m(g(x)) for every row g of C (N, d+1)."""
    N, d1 = C.shape
    t = np.zeros(N, dtype=np.int64)
    add, mul, eta = ext.add, ext.mul, ext.eta
    Cc = [C[:, j].astype(np.int32) for j in range(d1)]
    for x in range(ext.Q):
        mulx = mul[:, x]
        acc = Cc[d1 - 1].copy()
        for j in range(d1 - 2, -1, -1):
            acc = add[mulx[acc], Cc[j]]
        t += eta[acc]
    return t

def S_from_counts(t_list, q, d, n):
    """Given t_m (m = 1..G) for every g, return S_g(n) (exact integers) via Newton identities and the functional equation."""
    G = (d - 1) // 2; eps = 1 if d % 2 == 0 else 0
    s = -1 if (((q - 1) // 2) * d) % 2 == 1 else 1
    N = len(t_list[0]) if G >= 1 else None
    if G == 0:
        return None
    p = {m: -(s ** m) * t_list[m - 1] - eps for m in range(1, G + 1)}  # power sums of the 2G inverse roots, m <= G
    e = {0: np.ones(N, dtype=np.int64)}
    for k in range(1, G + 1):
        acc = np.zeros(N, dtype=np.int64)
        for i in range(1, k + 1):
            acc += (-1) ** (i - 1) * e[k - i] * p[i]
        assert np.all(acc % k == 0), 'Newton divisibility'
        e[k] = acc // k
    for k in range(G + 1, 2 * G + 1):
        e[k] = q ** (k - G) * e[2 * G - k]
    for m in range(G + 1, n + 1):
        acc = np.zeros(N, dtype=np.int64)
        for i in range(1, min(m, 2 * G) + 1):
            if i == m: acc += (-1) ** (m - 1) * m * e[m]
            else: acc += (-1) ** (i - 1) * e[i] * p[m - i]
        p[m] = acc
    Nn = -p[n] - eps; N1 = -p[1] - eps
    num = Nn - N1
    assert np.all(num % n == 0), 'S divisibility'
    return num // n

def count_irreducibles(q, n):
    # I_n = (1/n) sum_{d|n} mu(n/d) q^d
    def mu(k):
        r = 1; m = k; p = 2
        while p * p <= m:
            if m % p == 0:
                m //= p
                if m % p == 0: return 0
                r = -r
            p += 1
        if m > 1: r = -r
        return r
    return sum(mu(n // d) * q ** d for d in range(1, n + 1) if n % d == 0) // n

def coprime_sqfree_count(q, n, m):
    """Number of monic squarefree polynomials of degree m coprime to a fixed irreducible of degree n: [u^m] (1-qu^2)/((1-qu)(1+u^n))."""
    if m < 0: return 0
    # series of (1-qu^2)/(1-qu) = 1 + q u + (q^2-q) u^2 + (q^3-q^2) u^3 ...
    a = [1] + [q ** k - (q ** (k - 1) if k >= 2 else 0) for k in range(1, m + 1)]
    if m >= 1: a[1] = q
    # multiply by 1/(1+u^n) = sum (-1)^j u^{jn}
    return sum((-1) ** j * a[m - j * n] for j in range(0, m // n + 1))

def usp_moments(G, ns, NG):
    th = (np.arange(NG) + 0.5) * math.pi / NG
    grids = np.meshgrid(*([th] * G), indexing='ij'); dens = np.ones_like(grids[0])
    for i in range(G):
        dens = dens * np.sin(grids[i]) ** 2
        for j in range(i + 1, G): dens = dens * (np.cos(grids[i]) - np.cos(grids[j])) ** 2
    dens /= dens.sum(); tr = {n: sum(2 * np.cos(n * g) for g in grids) for n in ns}
    return {(a, b): float((tr[a] * tr[b] * dens).sum()) for a in ns for b in ns}

def run(q, n, dlist, NG=None):
    In = count_irreducibles(q, n)
    rows = []
    exts = {}
    for d in dlist:
        t0 = time.time()
        G = (d - 1) // 2
        C = squarefree_monics(q, d); ng = len(C)
        assert ng == (q if d == 1 else (q - 1) * q ** (d - 1)), (ng, d)
        if G >= 1:
            ts = []
            for m in range(1, G + 1):
                if m not in exts: exts[m] = Ext(q, m)
                ts.append(point_sums(C, exts[m]))
            S = S_from_counts(ts, q, d, n)
            sumS2 = int((S.astype(object) ** 2).sum()) if ng < 2000 else int(np.sum(S.astype(np.float64) ** 2))
            sumS2 = int(sum(int(x) * int(x) for x in S)) if ng < 200000 else int(np.sum((S * S).astype(np.int64)))
        else:
            sumS2 = 0
        D = ng * In - In * coprime_sqfree_count(q, n, d - n)
        Pi = sumS2 - D
        # Haar prediction
        if G >= 1:
            ng_ = NG or {1: 4000, 2: 800, 3: 160, 4: 48}[G]
            M = usp_moments(G, [1, n], ng_)
            Mnn, Mn1, M11 = M[(n, n)], M[(n, 1)], M[(1, 1)]
        else:
            Mnn = Mn1 = M11 = 0.0
        pred_S2 = ng / n ** 2 * (q ** n * Mnn - 2 * q ** ((n + 1) // 2) * Mn1 + q * M11)
        Pi_pred = pred_S2 - D
        ku = q ** n / (ng * In * (In - 1))
        rows.append((d, G, ng, D, sumS2, Pi, Pi_pred, Mnn, Mn1, M11, ku, time.time() - t0))
        print('q=%d n=%d d=%d G=%d #g=%d I_n=%d | sumS2=%d D=%d Pi=%d | Haar: Mnn=%.4f Mn1=%.4f M11=%.4f pred_sumS2=%.1f Pi_pred=%.1f | resid=%.1f resid/D=%.5f resid*sqrt(q)/D=%.4f | ku: exact=%.4f pred=%.4f | %.1fs'
              % (q, n, d, G, ng, In, sumS2, D, Pi, Mnn, Mn1, M11, pred_S2, Pi_pred, Pi - Pi_pred, (Pi - Pi_pred) / D, (Pi - Pi_pred) * math.sqrt(q) / D, Pi * ku, Pi_pred * ku, time.time() - t0), flush=True)
    return rows

if __name__ == '__main__':
    q = int(sys.argv[1]); n = int(sys.argv[2]); dlist = [int(x) for x in sys.argv[3].split(',')]
    NG = int(sys.argv[4]) if len(sys.argv) > 4 else None
    run(q, n, dlist, NG)
