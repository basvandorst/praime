"""Round 203: Weil's quadratic form on L^2[-a, a] (u = ln x, support length L = 2a), place by place.

Q_L(f) = pole + arch - sum_{n <= e^L} C_n,   g(w) = int f(x) f(x - w) dx,
  pole(f) = 2 int g(w) cosh(w/2) dw = 2 (int f e^{x/2}) (int f e^{-x/2}),
  arch(f) = (psi(1/4) - ln pi) g(0) - int_0^inf k(u) [2 g(u) - 2 g(0)] du,  k(u) = e^{-u/2}/(1 - e^{-2u}),
  C_n(f)  = Lambda(n) n^{-1/2} 2 g(ln n).
Basis: orthonormal Legendre phi_j(x) = sqrt((2j+1)/(2a)) P_j(x/a), j < N (parity of j = parity of phi_j,
so the even and odd sectors are the even- and odd-index blocks).  Arithmetic: python-flint arb (ball
arithmetic for the matrix entries; quadrature truncation of the archimedean integral is NOT enclosed, it is
controlled by the Qu test), eigenvalues with mpmath.eigsy on the midpoints.
A 'system' is a list of (x, weight factor): Euler factor at the real point x > 1 with weight (1+eps) ln x,
contributing all powers x^k <= e^L.  The primes are [(p, 1) for p prime].
"""
import sys, json, time
from flint import arb, arb_mat, ctx
from mpmath import mp, mpf, matrix, eigsy
from sympy import primerange


def gl(Q):
    return [arb.legendre_p_root(Q, k, weight=True) for k in range(Q)]


def phi_rows(N, a, xs):
    """rows[i][j] = phi_j(xs[i])"""
    out = []
    nrm = [(arb(2 * j + 1) / (2 * a)).sqrt() for j in range(N)]
    for x in xs:
        t = x / a
        p0, p1 = arb(1), t
        row = [p0, p1][:N]
        for j in range(1, N - 1):
            p0, p1 = p1, ((2 * j + 1) * t * p1 - j * p0) / (j + 1)
            row.append(p1)
        out.append([row[j] * nrm[j] for j in range(N)])
    return out


class Form:
    def __init__(self, L, N, prec=400, Qu=None):
        ctx.prec = prec
        self.L = arb(L) if not isinstance(L, arb) else L
        self.a = self.L / 2
        self.N = N
        self.Qi = gl(N + 2)
        self.Qu = Qu or (N + 70)
        self._arch = None
        self._pole = None

    def G(self, w):
        """G[m][n] = int_{w-a}^{a} phi_m(x) phi_n(x - w) dx, 0 <= w <= 2a."""
        a, N = self.a, self.N
        lo, hi = w - a, a
        h, c = (hi - lo) / 2, (hi + lo) / 2
        xs = [c + h * t for t, _ in self.Qi]
        Pm = phi_rows(N, a, xs)
        Pn = phi_rows(N, a, [x - w for x in xs])
        A = arb_mat(N, len(xs), [Pm[i][m] * (self.Qi[i][1] * h) for m in range(N) for i in range(len(xs))])
        B = arb_mat(len(xs), N, [Pn[i][n] for i in range(len(xs)) for n in range(N)])
        return A * B

    def sym(self, w):
        G = self.G(w)
        return G + G.transpose()

    def pole(self):
        if self._pole is None:
            a, N = self.a, self.N
            nodes = gl(N + 40)
            xs = [a * t for t, _ in nodes]
            P = phi_rows(N, a, xs)
            al = [sum((P[i][j] * (nodes[i][1] * a * (xs[i] / 2).exp()) for i in range(len(xs))), arb(0)) for j in range(N)]
            be = [(-1) ** j * al[j] for j in range(N)]
            self._pole = arb_mat(N, N, [al[m] * be[n] + be[m] * al[n] for m in range(N) for n in range(N)])
        return self._pole

    def arch(self):
        if self._arch is None:
            N, L = self.N, self.L
            I = arb_mat(N, N, [arb(1) if m == n else arb(0) for m in range(N) for n in range(N)])
            a0 = arb(1).__truediv__(4).digamma() - arb.pi().log()
            tail = arb(0)
            j = 0
            while True:
                term = (-(2 * j + arb(1) / 2) * L).exp() / (2 * j + arb(1) / 2)
                tail += term
                j += 1
                if term < arb(2) ** (-ctx.prec - 10):
                    break
            M = I * (a0 + 2 * tail)
            for t, w in gl(self.Qu):
                u = self.a * (t + 1)
                k = (-u / 2).exp() / (1 - (-2 * u).exp())
                M = M - (self.sym(u) - I * 2) * (k * w * self.a)
            self._arch = M
        return self._arch

    def atom(self, x, weight=1):
        """sum over k of weight * ln x * x^{-k/2} * 2 g(k ln x); returns list of (k, matrix)."""
        x = arb(x) if not isinstance(x, arb) else x
        lx = x.log()
        out = []
        k = 1
        while (k * lx < self.L) is True:
            out.append((k, self.sym(k * lx) * (weight * lx * x ** (-arb(k) / 2))))
            k += 1
        return out

    def datom(self, x):
        """derivative in x of the atom matrix sum_k ln x x^{-k/2} sym(k ln x): central difference, h = 1e-30 x."""
        x = arb(x)
        h = arb(10) ** (-(ctx.prec // 10))
        S = None
        for s in (1, -1):
            for _, M in self.atom(x * (1 + s * h)):
                S = M * s if S is None else S + M * s
        return S * (1 / (2 * h * x))


def to_mp(M, idx):
    n = len(idx)
    A = matrix(n, n)
    for i, p in enumerate(idx):
        for j, q in enumerate(idx):
            A[i, j] = mpf(M[p, q].mid().str(ctx.prec // 3, radius=False))
    return A


def sector_idx(N, par):
    return [j for j in range(N) if j % 2 == par]


def lowest(Mmp, k=3):
    E, V = eigsy(Mmp)
    order = sorted(range(len(E)), key=lambda i: E[i])
    return [E[i] for i in order[:k]], [V[:, i] for i in order[:k]]


def rq(v, Mmp):
    return (v.T * Mmp * v)[0, 0]


def edge(v, idx, a):
    """f(a) for the unit vector v in the sector (f(-a) = parity * f(a))."""
    return sum(v[i] * mp.sqrt(mpf(2 * j + 1) / (2 * a)) for i, j in enumerate(idx))


def analyse(L, N, prec=400, system=None, Qu=None, places=True):
    """lowest eigenpairs per sector and the Rayleigh quotient of every place on the minimiser."""
    mp.prec = prec
    F = Form(L, N, prec, Qu)
    X = float(F.L.exp().mid())
    if system is None:
        system = [(p, 1) for p in primerange(2, int(X + 1e-9) + 1)]
    pieces = {'arch': F.arch(), 'pole': F.pole()}
    for x, wgt in system:
        for k, M in F.atom(x, wgt):
            pieces['%s^%d' % (x, k)] = M * (-1)
    tot = None
    for M in pieces.values():
        tot = M if tot is None else tot + M
    res = {'L': float(F.L.mid()), 'X': X, 'N': N, 'prec': prec, 'radius': float(max(tot[i, j].rad() for i in range(N) for j in range(N)))}
    a = mpf(F.a.mid().str(prec // 3, radius=False))
    for par, name in ((0, 'even'), (1, 'odd')):
        idx = sector_idx(N, par)
        ev, vec = lowest(to_mp(tot, idx))
        d = {'eig': [mp.nstr(e, 12) for e in ev], 'edge': [mp.nstr(edge(v, idx, a), 12) for v in vec]}
        if places:
            d['places'] = {key: mp.nstr(rq(vec[0], to_mp(M, idx)), 25) for key, M in pieces.items()}
        res[name] = d
    return res, F, pieces, tot


def geig(Q, C):
    """extreme eigenvalues mu of C v = mu Q v (Q positive definite): Q - eps C is singular first at eps = 1/mu."""
    Lc = mp.cholesky(Q)
    Li = mp.inverse(Lc)
    B = Li * C * Li.T
    B = (B + B.T) / 2
    E = eigsy(B, eigvals_only=True)
    return min(E), max(E)


def sector_data(L, N, prec, system=None):
    """per sector: Q, lowest eigenpair, and per point x of the system the weight matrix C_x and its x-derivative."""
    mp.prec = prec
    res, F, pieces, tot = analyse(L, N, prec, system=system, places=False)
    if system is None:
        system = [(p, 1) for p in primerange(2, int(res['X'] + 1e-9) + 1)]
    out = {}
    for par, name in ((0, 'even'), (1, 'odd')):
        idx = sector_idx(N, par)
        Q = to_mp(tot, idx)
        ev, vec = lowest(Q, 2)
        d = {'Q': Q, 'lam': ev[0], 'lam2': ev[1], 'v': vec[0], 'C': {}, 'D': {}}
        for x, _ in system:
            C = None
            for _, M in F.atom(x):
                C = M if C is None else C + M
            if C is None:
                continue
            d['C'][x] = to_mp(C, idx)
            d['D'][x] = to_mp(F.datom(x), idx)
        out[name] = d
    return out


def predict(X, N, prec):
    """first-order thresholds from the true primes only (baseline; printed BEFORE registration)."""
    sd = sector_data(arb(X).log(), N, prec)
    rows = []
    for x in sd['even']['C']:
        r = {'p': x}
        for s in ('even', 'odd'):
            d = sd[s]
            c = rq(d['v'], d['C'][x]); dd = rq(d['v'], d['D'][x])
            r[s] = {'lam': mp.nstr(d['lam'], 8), 'lam2': mp.nstr(d['lam2'], 8), 'c': mp.nstr(c, 8), 'd': mp.nstr(dd, 8),
                    'eps1': mp.nstr(d['lam'] / c, 6), 'delta1': mp.nstr(d['lam'] / dd, 6)}
        rows.append(r)
    return rows


NONLIN = {('3', 2), ('4', 3)}


def exact_thresholds(X, N, prec):
    """exact (in this basis) thresholds: weight factor 1 + eps of prime p, and position p + delta (linearised),
    per sector, by the generalised eigenproblem; plus a direct nonlinear recomputation at 0.5 and 1.5 times
    the linearised position threshold."""
    L = arb(X).log()
    sd = sector_data(L, N, prec)
    primes = list(sd['even']['C'])
    rows = []
    for x in primes:
        r = {'p': x}
        for s in ('even', 'odd'):
            d = sd[s]
            lo, hi = geig(d['Q'], d['C'][x])
            lo2, hi2 = geig(d['Q'], d['D'][x])
            r[s] = {'eps+': mp.nstr(1 / hi, 6) if hi > 0 else None, 'eps-': mp.nstr(1 / lo, 6) if lo < 0 else None,
                    'delta+': mp.nstr(1 / hi2, 6) if hi2 > 0 else None, 'delta-': mp.nstr(1 / lo2, 6) if lo2 < 0 else None}
        dp = min(mpf(r[s]['delta+']) for s in ('even', 'odd') if r[s]['delta+'])
        dm = max(mpf(r[s]['delta-']) for s in ('even', 'odd') if r[s]['delta-'])
        r['nonlinear'] = {}
        if (str(X), x) not in NONLIN:
            rows.append(r)
            continue
        for tag, dl in (('+0.5', dp / 2), ('+1.5', 3 * dp / 2), ('-0.5', dm / 2), ('-1.5', 3 * dm / 2)):
            xs = arb(x) + arb(mp.nstr(dl, 40))
            system = [(q, 1) if q != x else (xs, 1) for q in primes]
            res, *_ = analyse(L, N, prec, system=system, places=False)
            r['nonlinear'][tag] = mp.nstr(min(mpf(res['even']['eig'][0]), mpf(res['odd']['eig'][0])), 4)
        rows.append(r)
    return rows


def lam_sys(Xs, N, prec, system):
    """lowest eigenvalue per sector for a system given as a function X -> list of (x, weight)."""
    L = arb(Xs).log()
    res, *_ = analyse(L, N, prec, system=system(float(Xs)) if system else None, places=False)
    return mpf(res['even']['eig'][0]), mpf(res['odd']['eig'][0])


SYSTEMS = {
    'true': None,
    'empty': lambda X: [],
    'move2to2.1': lambda X: [(arb('2.1'), 1)] + [(p, 1) for p in primerange(3, int(X + 1e-9) + 1)],
    'w2x1.01': lambda X: [(2, arb('1.01'))] + [(p, 1) for p in primerange(3, int(X + 1e-9) + 1)],
    'w2x0.99': lambda X: [(2, arb('0.99'))] + [(p, 1) for p in primerange(3, int(X + 1e-9) + 1)],
    'drop7': lambda X: [(p, 1) for p in primerange(2, int(X + 1e-9) + 1) if p != 7],
    'drop3': lambda X: [(p, 1) for p in primerange(2, int(X + 1e-9) + 1) if p != 3],
}


def lstar(name, lo, hi, N, prec, steps=8):
    """bisection for the smallest X in (lo, hi) with a negative eigenvalue (assumes one sign change)."""
    sysf = SYSTEMS[name]
    f = lambda X: min(lam_sys(mp.nstr(X, 20), N, prec, sysf))
    flo, fhi = f(lo), f(hi)
    assert flo > 0 > fhi, (name, flo, fhi)
    lo, hi = mpf(lo), mpf(hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    e, o = lam_sys(mp.nstr(hi, 20), N, prec, sysf)
    return {'system': name, 'X_lo': mp.nstr(lo, 9), 'X_hi': mp.nstr(hi, 9), 'sector': 'even' if e < o else 'odd'}


def corner(n, N, prec, h=mpf('0.001')):
    """one-sided slopes of the lowest eigenvalue of each sector at L = ln n (true primes), three-point formulas."""
    mp.prec = prec
    L0 = mp.log(n)
    vals = {}
    for k in (-2, -1, 1, 2):
        vals[k] = lam_sys(mp.nstr(mp.exp(L0 + k * h), 40), N, prec, None)
    # at L0 itself the atom n has weight zero: use the system without it (identical form)
    res, *_ = analyse(arb(n).log(), N, prec, places=False)
    out = {'n': n, 'N': N}
    for i, s in enumerate(('even', 'odd')):
        l0 = mpf(res[s]['eig'][0]); fa = mpf(res[s]['edge'][0])
        dm = (3 * l0 - 4 * vals[-1][i] + vals[-2][i]) / (2 * h)
        dpl = (-3 * l0 + 4 * vals[1][i] - vals[2][i]) / (2 * h)
        from sympy import factorint
        fac = factorint(n); lam = mp.log(list(fac)[0]) if len(fac) == 1 else mpf(0)
        J = -2 * lam / mp.sqrt(n) * (1 if s == 'even' else -1) * fa ** 2
        out[s] = {'lam': mp.nstr(l0, 8), 'edge': mp.nstr(fa, 8), 'slope-': mp.nstr(dm, 8), 'slope+': mp.nstr(dpl, 8),
                  'jump': mp.nstr(dpl - dm, 8), 'J_pred': mp.nstr(J, 8), 'ratio': mp.nstr((dpl - dm) / J, 8)}
    return out


if __name__ == '__main__':
    mode = sys.argv[1]
    t = time.time()
    if mode == 'base':
        X = sys.argv[2]; N = int(sys.argv[3]); prec = int(sys.argv[4]); ctx.prec = prec
        res, *_ = analyse(arb(X).log(), N, prec)
    elif mode == 'pred':
        X = sys.argv[2]; N = int(sys.argv[3]); prec = int(sys.argv[4]); ctx.prec = prec
        res = {'X': X, 'N': N, 'rows': predict(X, N, prec)}
    elif mode == 'cf':
        X = sys.argv[2]; N = int(sys.argv[3]); prec = int(sys.argv[4]); ctx.prec = prec
        res = {'X': X, 'N': N, 'rows': exact_thresholds(X, N, prec)}
    elif mode == 'lstar':
        N = int(sys.argv[5]); prec = int(sys.argv[6]); ctx.prec = prec; mp.prec = prec
        res = lstar(sys.argv[2], mpf(sys.argv[3]), mpf(sys.argv[4]), N, prec); res['N'] = N
    elif mode == 'corner':
        N = int(sys.argv[3]); prec = int(sys.argv[4]); ctx.prec = prec
        res = corner(int(sys.argv[2]), N, prec, mpf(sys.argv[5]) if len(sys.argv) > 5 else mpf('0.001'))
    elif mode == 'lam':
        N = int(sys.argv[4]); prec = int(sys.argv[5]); ctx.prec = prec; mp.prec = prec
        e, o = lam_sys(sys.argv[3], N, prec, SYSTEMS[sys.argv[2]])
        res = {'system': sys.argv[2], 'X': sys.argv[3], 'N': N, 'even': mp.nstr(e, 10), 'odd': mp.nstr(o, 10)}
    res['time'] = round(time.time() - t, 1)
    print(json.dumps(res))
