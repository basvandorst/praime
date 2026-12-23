"""Pilot B: Beurling systems near the real primes. Library."""
import numpy as np, math

def real_primes(X):
    X = int(X); s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0].astype(np.float64)

def add_prime(S, p, X):
    """S sorted array of integers <= X; return sorted array with all p^a * S <= X added."""
    parts = [S]; T = S
    while True:
        k = np.searchsorted(T, X / p * (1 + 1e-12), 'right')
        T = p * T[:k]; T = T[T <= X]
        if T.size == 0: break
        parts.append(T)
    return np.sort(np.concatenate(parts), kind='stable')

def add_large(S, Q, X):
    """Q primes with q*q' > X for all pairs (and q^2 > X); S has no factor from Q."""
    parts = [S]
    ks = np.searchsorted(S, X / Q * (1 + 1e-12), 'right')
    for q, k in zip(Q, ks):
        T = q * S[:k]; parts.append(T[T <= X])
    return np.sort(np.concatenate(parts), kind='stable')

def gen_integers(primes, X):
    """All products (with multiplicity) <= X of the generators, sorted."""
    primes = np.sort(np.asarray(primes, dtype=np.float64)); primes = primes[primes <= X]
    R = math.sqrt(X); S = np.array([1.0])
    for p in primes[primes <= R]: S = add_prime(S, p, X)
    return add_large(S, primes[primes > R], X)

def greedy(seed, A, t, X, verbose=False):
    """Greedy world: after the seed primes, the next prime sits at the first x with
    N(x-) - A x = -t  (N counts the integers generated so far).  seed=[], A=1, t=1
    is the sieve of Eratosthenes read backwards and returns the real primes."""
    primes = [float(p) for p in seed]
    if not primes: primes = [(1 + t) / A]
    S = np.array([1.0])
    for p in primes: S = add_prime(S, p, X)
    p1 = min(primes); f = max(primes); R = math.sqrt(X)
    while f < X:
        x1 = min(f * p1, X * (1 + 1e-9))
        j0 = np.searchsorted(S, f, 'right') - 1
        j1 = np.searchsorted(S, x1, 'left') - 1          # last s_j < x1
        j = np.arange(j0, j1 + 1)
        nxt = np.empty(j.size); nxt[:-1] = S[j0 + 1:j1 + 1]; nxt[-1] = x1
        g = A * nxt - (j + 1) - t
        K = np.maximum.accumulate(np.maximum(np.ceil(g - 1e-9), 0)).astype(np.int64)
        c = np.diff(np.concatenate(([0], K)))
        js = np.repeat(j, c); ks = np.arange(js.size)
        Q = (js + 1 + ks + t) / A
        Q = np.maximum(Q, f * (1 + 1e-15)) if Q.size else Q
        if Q.size:
            if f < R:
                for q in Q: S = add_prime(S, q, X)
            else:
                S = add_large(S, Q[Q <= X], X)
            primes.extend(Q[Q <= X].tolist())
        f = x1
        if verbose: print('chunk to %.1f, primes %d, integers %d' % (f, len(primes), S.size), flush=True)
    return np.array(primes), S

# ---------- statistics ----------
def int_error(S, A):
    """D(x) = N(x) - A x at each integer: just after (hi) and just before (lo)."""
    n = np.arange(1, S.size + 1)
    return n - A * S, n - 1 - A * S

def windows(x, v, lo=1e3, ratio=2.0):
    """rms and max|v| of v in windows [w, ratio*w)."""
    out = []; w = lo
    while w * ratio <= x[-1] * 1.0001:
        m = (x >= w) & (x < w * ratio)
        if m.sum() > 5: out.append((w * math.sqrt(ratio), math.sqrt(np.mean(v[m]**2)), np.max(np.abs(v[m])), np.mean(v[m])))
        w *= ratio
    return np.array(out)

def slope(W, col=1):
    """least-squares slope of ln(col) against ln x, with a 1-sigma error from the scatter."""
    lx = np.log(W[:, 0]); ly = np.log(W[:, col])
    c = np.polyfit(lx, ly, 1); r = ly - np.polyval(c, lx)
    se = math.sqrt(np.sum(r**2) / max(len(lx) - 2, 1) / np.sum((lx - lx.mean())**2))
    return c[0], se

def psi_error(primes, X, npts=20000, lo=100.0):
    """E(x) = psi_B(x) - x on a ln grid."""
    primes = np.sort(primes); pos = [primes]; wt = [np.log(primes)]
    k = 2
    while primes[0]**k <= X:
        m = primes**k <= X; pos.append(primes[m]**k); wt.append(np.log(primes[m])); k += 1
    pos = np.concatenate(pos); wt = np.concatenate(wt); o = np.argsort(pos); pos = pos[o]; cw = np.cumsum(wt[o])
    x = np.exp(np.linspace(math.log(lo), math.log(X), npts))
    i = np.searchsorted(pos, x, 'right')
    psi = np.where(i > 0, cw[np.maximum(i - 1, 0)], 0.0)
    return x, psi - x

def var_stat(primes, X, delta=0.1, lo=1e3):
    """Fact-2050 statistic: Delta(x) = psi((1+d)x) - psi(x) - d x; windows of mean Delta^2/(d x)."""
    x, E = psi_error(primes, X * 0.9999, npts=40000, lo=lo / 2)
    x2, E2 = psi_error_at(primes, x * (1 + delta))
    m = x * (1 + delta) <= X
    D = (E2 - E)[m]; x = x[m]
    return windows(x, D / np.sqrt(delta * x), lo=lo)

def psi_error_at(primes, xs):
    primes = np.sort(primes); X = xs.max(); pos = [primes]; wt = [np.log(primes)]
    k = 2
    while primes[0]**k <= X:
        m = primes**k <= X; pos.append(primes[m]**k); wt.append(np.log(primes[m])); k += 1
    pos = np.concatenate(pos); wt = np.concatenate(wt); o = np.argsort(pos); pos = pos[o]; cw = np.cumsum(wt[o])
    i = np.searchsorted(pos, xs, 'right')
    return xs, np.where(i > 0, cw[np.maximum(i - 1, 0)], 0.0) - xs

def fit_A(S, lo):
    """density A by least squares of N(x) = A x + c on x >= lo (used when no product is available)."""
    m = S >= lo; n = np.arange(1, S.size + 1)[m] - 0.5
    return np.polyfit(S[m], n, 1)

def report(name, primes, S, A, X, lo=1e3):
    hi, lw = int_error(S, A)
    mid = 0.5 * (hi + lw)
    W = windows(S, mid, lo=lo)
    Wm = windows(S, np.maximum(np.abs(hi), np.abs(lw)), lo=lo)
    b, bse = slope(W, 1); bm, bmse = slope(Wm, 2)
    x, E = psi_error(primes, X)
    WE = windows(x, E, lo=lo)
    th, thse = slope(WE, 1)
    V = var_stat(primes, X, 0.1, lo=lo)
    v, vse = slope(V, 1)                      # rms of Delta/sqrt(dx) ~ x^(theta-1/2)
    print('%-34s A=%.6f pi=%6d N=%8d | D rms last %.3g, sup|D| %.4g, b_rms %.3f(%.3f) b_sup %.3f(%.3f) | E rms last/sqrt(x) %.3f, theta_E %.3f(%.3f) theta_var %.3f(%.3f)'
          % (name, A, primes.size, S.size, W[-1, 1], Wm[:, 2].max(), b, bse, bm, bmse, WE[-1, 1] / math.sqrt(WE[-1, 0]), th, thse, v + 0.5, vse), flush=True)
    return dict(name=name, A=A, b=b, bse=bse, bsup=bm, theta=th, thse=thse, thvar=v + 0.5, W=W, Wm=Wm, WE=WE, V=V)

# ---------- zeta_B in the strip, from the integers ----------
def zeta_B(S, A, s, ncut=12):
    """zeta_B(s) = sum_{n<=Y} n^-s - N(Y) Y^-s + A s Y^(1-s)/(s-1) + s int_Y^inf D x^(-s-1) dx;
    the tail is replaced by Dbar Y^-s (Dbar = mean of D on [Y/2, Y]); mean and spread over ncut cutoffs Y."""
    C = np.cumsum(np.exp(-s * np.log(S)))
    n = S.size; est = []
    Dall = np.arange(1, n + 1) - 0.5 - A * S
    for k in np.linspace(0.6 * n, n - 1, ncut).astype(int):
        Y = S[k]; h = np.searchsorted(S, Y / 2)
        Dbar = Dall[h:k + 1].mean()
        est.append(C[k] - (k + 1) * Y**(-s) + A * s * Y**(1 - s) / (s - 1) + Dbar * Y**(-s))
    est = np.array(est)
    return est.mean(), np.abs(est - est.mean()).max()

def find_zeros(S, A, sig=(0.5, 1.0, 0.05), tmax=30.0, dt=0.1, Xscan=1e5, top=6):
    """coarse scan of |zeta_B| on a grid (integers <= Xscan), local minima refined by secant steps on all of S."""
    Ss = S[S <= Xscan]
    sg = np.arange(sig[0], sig[1] + 1e-9, sig[2]); tt = np.arange(dt, tmax + 1e-9, dt)
    M = np.empty((sg.size, tt.size))
    for a, s0 in enumerate(sg):
        for b, t0 in enumerate(tt):
            M[a, b] = abs(zeta_B(Ss, A, complex(s0, t0), ncut=4)[0])
    cands = []
    for a in range(sg.size):
        for b in range(1, tt.size - 1):
            v = M[a, b]
            nb = M[max(a - 1, 0):a + 2, b - 1:b + 2]
            if v <= nb.min() and v < 0.25: cands.append((v, sg[a], tt[b]))
    cands.sort(); zeros = []
    for v, s0, t0 in cands[:3 * top]:
        z = complex(s0, t0); h = 1e-3
        for it in range(12):
            f = zeta_B(S, A, z)[0]; d = (zeta_B(S, A, z + h)[0] - f) / h
            if d == 0: break
            step = -f / d
            if abs(step) > 0.3: step *= 0.3 / abs(step)
            z += step
            if abs(step) < 1e-7: break
        f, err = zeta_B(S, A, z)
        d = (zeta_B(S, A, z + h)[0] - f) / h
        if abs(f) < 1e-4 and 0.3 < z.real < 1.05 and z.imag > -0.5 and all(abs(z - w[0]) > 1e-3 for w in zeros):
            zeros.append((z, err / max(abs(d), 1e-12)))      # position error ~ value error / |zeta'|
    zeros.sort(key=lambda w: w[0].imag)
    return zeros

def real_zero(S, A, lo=0.5, hi=0.995, n=100):
    """sign changes of zeta_B on the real segment (lo, hi)."""
    xs = np.linspace(lo, hi, n); v = np.array([zeta_B(S, A, complex(x, 0))[0].real for x in xs])
    out = []
    for i in np.nonzero(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        out.append(xs[i] - v[i] * (xs[i + 1] - xs[i]) / (v[i + 1] - v[i]))
    return out, v

def planted(P, X, beta=0.75, gam=5.0, x0=20.0, frac=0.37):
    """Real primes with primes deleted/added so that psi_B(x) = psi(x) - 2 Re x^rho0/rho0 (rho0 = beta + i gam):
    zeta_B = zeta * (s - rho0)(s - conj rho0) * (analytic, nonzero).  Returns primes, ln of the density factor."""
    v = np.linspace(math.log(x0), math.log(X) + 30, 400001)
    dens = 2 * np.exp(beta * v) * np.cos(gam * v) / v            # d(deleted count)/dv
    T = np.concatenate(([0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(v))))
    net = np.round(np.interp(np.log(P), v, T)); net[P < x0] = 0
    d = np.diff(np.concatenate(([0], net)))
    gap = np.diff(np.concatenate((P, [P[-1] + 2])))
    keep = d <= 0; add = P[d < 0] + frac * gap[d < 0]
    # deleted where d > 0 (count rises), added where d < 0
    keep = ~(d > 0)
    out = np.sort(np.concatenate((P[keep], add)))
    lnA = np.sum(np.log1p(-1 / P[d > 0])) - np.sum(np.log1p(-1 / add))
    # tail beyond X: ln A_tail = - int_X^inf dens(u) du/u^(1)... = - int e^(-v) dens dv
    m = v >= math.log(X); w = np.exp(-v[m]) * dens[m]
    lnA_tail = -np.sum(0.5 * (w[1:] + w[:-1]) * np.diff(v[m]))
    return out, lnA, lnA_tail, int((d > 0).sum()), int((d < 0).sum()), int(np.abs(d).max())
