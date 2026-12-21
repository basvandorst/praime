#!/usr/bin/env python3
"""Origin deficit of the pinned sieve: exact mirror term from HL 4-point correlations.

Pattern: s(n) = 1 iff gcd(n, prod_{p<=z} p) = 1 (period Q = prod p, 2 included).
Window [1, X], lags h even, 2 <= h <= H = X/2.  Pair function g_h(n) = s(n) s(n+h).
Raw statistic: E_y(h) = sum_{n=y+1}^{y+X} g_h(n) - X C(h),  C(h) = prod_p (1 - nu_p(h)/p).
D = sum_h A_0(h)  (Poisson scale, raw).

Identities (periodic pattern, exact):
  E_gen(h) := mean_y E_y(h)^2 = sum_m (X - |m|)_+ rho_h(m),  rho_h(m) = S4_h(m) - C(h)^2,
      S4_h(m) = prod_p (1 - nu_p({0,h,m,m+h})/p)   (HL 4-point density of two h-pairs at separation m)
  mirror term of the ray: M(h) = sum_m T(m) rho_h(m),  T(m) = #{n,n' in [1,X]: n+n'+h = m}
      (= HL 4-point cross-correlation between the window and its mirror image).
  E_0(h)^2 = E_gen(h) + M(h) + F(h),  F = remainder (non-mirror Fourier cross terms).
Modes:
  small z (<= 17): check E_gen against the average over all translates by FFT, print shares.
  large z: E_gen by the formula only (no translates), sampled or full h.
"""
import sys, time
import numpy as np

def primes_upto(z):
    s = np.ones(z + 1, bool); s[:2] = False
    for i in range(2, int(z ** .5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]

def pattern(Q, P):
    s = np.ones(Q, np.int8)
    for p in P: s[::p] = 0
    return s

def C_of(h, P):
    c = 1.0
    for p in P: c *= 1 - (1 if h % p == 0 else 2) / p
    return c

def rho(h, mmax, P):
    """rho_h(m) for m = 0..mmax (even in m), as float64 array.  Slice updates, O(mmax * sum 1/p)."""
    S = np.ones(mmax + 1)
    for p in P:
        p = int(p); rh = h % p
        if p == 2:
            if rh: raise ValueError("odd h")
            S[0::2] *= 0.5; S[1::2] = 0.0
            continue
        if rh == 0:
            S *= 1 - 2 / p                      # generic nu = 2
            S[0::p] *= (1 - 1 / p) / (1 - 2 / p)
        else:
            S *= 1 - 4 / p                      # generic nu = 4
            S[0::p] *= (1 - 2 / p) / (1 - 4 / p)
            S[rh::p] *= (1 - 3 / p) / (1 - 4 / p)
            S[(p - rh) % p::p] *= (1 - 3 / p) / (1 - 4 / p)
    return S - C_of(h, P) ** 2

def Egen_and_mirror(h, X, P):
    r = rho(h, 2 * X + h, P)
    m = np.arange(2 * X + h + 1)
    tri_d = np.clip(X - m, 0, None); tri_d[0] = X          # (X-|m|) for m>=0, double m>0
    Egen = X * r[0] + 2 * np.dot(tri_d[1:X], r[1:X])
    T = np.clip(X - np.abs(m - h - X - 1), 0, None)
    M = np.dot(T, r)
    return Egen, M

def ray_energy(s, X, H, hs):
    """A_0(h) and E_0(h) for the window [1,X], pattern s (array indexed by n, long enough)."""
    w = s[1:X + 1].astype(np.float64)
    n = len(s)
    L = 1
    while L < X + H + 1: L *= 2
    f1 = np.fft.rfft(w, L); f2 = np.fft.rfft(s[:X + H + 1].astype(np.float64), L)
    corr = np.fft.irfft(np.conj(f1) * f2, L)   # corr[h] = sum_n w[n-1] s[n-1+h]... check below
    # corr[k] = sum_j w[j] s[j+k]  (j from 0) with w[j]=s[j+1]: = sum_{n=1}^{X} s(n) s(n+k-1)?? fix: use explicit
    return corr

def ray_counts(s, X, hs):
    """A_0(h) = sum_{n=1}^X s(n) s(n+h) for h in hs, via FFT cross-correlation."""
    H = int(hs.max())
    a = s[1:X + 1].astype(np.float64)            # a[j] = s(j+1), j=0..X-1
    b = s[1:X + H + 1].astype(np.float64)        # b[j] = s(j+1), j=0..X+H-1
    L = 1
    while L < X + H + 1: L *= 2
    corr = np.fft.irfft(np.conj(np.fft.rfft(a, L)) * np.fft.rfft(b, L), L)
    # corr[k] = sum_j a[j] b[j+k] = sum_{n=1}^{X} s(n) s(n+k)
    return np.rint(corr[hs])

def translate_mean(s, Q, X, hs, Cs, nsamp=None, seed=1):
    """mean_y of (A_y(h) - X C(h))^2 over y in 0..Q-1 (all, or a sample), FFT per y."""
    H = int(hs.max())
    ss = np.concatenate([s, s[:X + H + 2]])
    ys = np.arange(Q) if nsamp is None else np.random.default_rng(seed).integers(0, Q, nsamp)
    acc = np.zeros(len(hs))
    L = 1
    while L < X + H + 1: L *= 2
    for y in ys:
        a = ss[y + 1:y + X + 1].astype(np.float64); b = ss[y + 1:y + X + H + 1].astype(np.float64)
        corr = np.fft.irfft(np.conj(np.fft.rfft(a, L)) * np.fft.rfft(b, L), L)
        acc += (np.rint(corr[hs]) - X * Cs) ** 2
    return acc / len(ys)

def run(z, X, full_translates, hstep=2, nsamp_tr=0):
    P = primes_upto(z)
    Q = 1
    for p in P: Q *= int(p)
    H = X // 2
    hs = np.arange(2, H + 1, hstep)
    t0 = time.time()
    if Q <= 2 * 10 ** 7:
        s = pattern(Q, P)
        s_long = np.concatenate([s] * (2 + (2 * X + 2 * H + 2) // Q))
    else:
        s = s_long = pattern(2 * X + 2 * H + 8, P)
    Cs = np.array([C_of(h, P) for h in hs])
    A0 = ray_counts(s_long, X, hs)
    E0 = A0 - X * Cs
    Eg = np.zeros(len(hs)); M = np.zeros(len(hs))
    for i, h in enumerate(hs):
        Eg[i], M[i] = Egen_and_mirror(int(h), X, P)
    # exact periodic E_gen check: mean over translates
    if full_translates:
        Etr = translate_mean(s, Q, X, hs, Cs)
    elif nsamp_tr:
        Etr = translate_mean(s, Q, X, hs, Cs, nsamp=nsamp_tr)
    else:
        Etr = None
    D = A0.sum()
    cls3 = (hs % 3 == 0)
    def rep(mask, name):
        d = A0[mask].sum()
        e_ray = (E0[mask] ** 2).sum(); eg = Eg[mask].sum(); mm = M[mask].sum()
        delta = e_ray - eg
        line = (f"  {name:8s} D={d:.4g} e_gen={eg/d:.5f} e_ray={e_ray/d:.5f} "
                f"Delta/e_gen={delta/eg:+.4f} Delta/D={100*delta/d:+.4f}% "
                f"M/e_gen={mm/eg:+.4f} M/D={100*mm/d:+.4f}% M/Delta={mm/delta:+.3f}")
        if Etr is not None:
            line += f" | translates e={Etr[mask].sum()/d:.5f}"
        print(line)
        return delta / d, mm / d
    print(f"z={z} X={X} u={np.log(X)/np.log(z):.2f} Q={Q} lags={len(hs)} (step {hstep})  [{time.time()-t0:.0f}s]")
    all_ = rep(np.ones(len(hs), bool), "all")
    a = rep(~cls3, "3 nmid h"); b = rep(cls3, "3 mid h")
    print(f"  class weight (3 nmid h : 3 mid h), measured Delta/D: {a[0]/b[0]:.3f}   mirror M/D: {a[1]/b[1]:.3f}")
    sys.stdout.flush()

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "small":
        for z, X in [(13, 1024), (13, 2048), (13, 4096), (17, 4096), (17, 8192)]:
            run(z, X, full_translates=(z == 13), nsamp_tr=(3000 if z == 17 else 0))
    elif mode == "check":
        # rho via product vs FFT autocorrelation of the periodic pair function, z=13, h=6 and h=10
        P = primes_upto(13); Q = int(np.prod(P)); s = pattern(Q, P).astype(np.float64)
        for h in (6, 10):
            g = s * np.roll(s, -h)
            C = g.mean()
            ac = np.fft.irfft(np.abs(np.fft.rfft(g)) ** 2, Q) / Q - C * C
            r = rho(h, 200, P)
            print("h", h, "C", C, C_of(h, P), "max|rho diff| m<=200:", np.abs(ac[:201] - r).max())
    elif mode == "shift":
        z = int(sys.argv[2]); X = int(sys.argv[3]); step = int(sys.argv[4])
        P = primes_upto(z); H = X // 2; hs = np.arange(2, H + 1, step)
        ks = [0, 1/8, 1/4, 1/2, 1, 2, 4, 8]
        acc = np.zeros(len(ks)); eg = 0.0; D = 0.0
        for h in hs:
            h = int(h); ymax = int(8 * X)
            r = rho(h, 2 * X + h + 2 * ymax, P); m = np.arange(len(r))
            tri_d = np.clip(X - m, 0, None)
            eg += X * r[0] + 2 * np.dot(tri_d[1:X], r[1:X]); D += X * C_of(h, P)
            for j, k in enumerate(ks):
                y = int(k * X)
                T = np.clip(X - np.abs(m - h - X - 1 - 2 * y), 0, None)
                acc[j] += np.dot(T, r)
        print(f"shift profile of the mirror term, z={z} X={X} lags={len(hs)}: e_gen={eg/D:.5f}")
        for k, a in zip(ks, acc):
            print(f"  y = {k:5.3f} X : M(y)/E_gen = {a/eg:+.4f}   M(y)/D = {100*a/D:+.4f} %")
    else:
        z = int(sys.argv[2]); X = int(sys.argv[3]); step = int(sys.argv[4]) if len(sys.argv) > 4 else 2
        run(z, X, full_translates=False, hstep=step)
