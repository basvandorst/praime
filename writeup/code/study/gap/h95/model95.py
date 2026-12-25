"""Own implementation of the per-direction line model (from the definition in h89/h41) and of the
integer-minus-real class sums, plus the frozen census as a function of the mode cutoff K.
Direction v = (p, -q) primitive, n = p^2+q^2, t = sqrt n, N = q p^{-1} mod n, s = N/n.
At radius r: phi = {r t}, theta = {floor(r t) N / n}, lambda = t^3 / r.
Line j (j = 0, 1, ...) at depth j + phi has half-width h_j = sqrt(2 (j + phi)/lambda) and points at
theta - j s + Z. Edge iff the first line with a point has >= 2 points; a point on the circle
(phi = theta = 0) gives no edge. Directions with n >= 4 and t <= (60 R)^(1/3), plus near-axis directions
(min(|q|,|p|) <= 3) up to t <= sqrt(2 (R+H)) + 3. Axis term: -4 r^(-2/3) (t = 1 edges lost at integer r)."""
import sys, json, math, time
import numpy as np
from math import gcd, isqrt

def npts(x, h):
    # number of integers in the open interval (x - h, x + h)
    return np.maximum(np.ceil(h - x) + np.ceil(h + x) - 1, 0)

def edge(lam, s, phi, th):
    E = np.zeros(lam.shape, np.int8); done = np.zeros(lam.shape, bool)
    jmax = int(lam.max() / 8) + 6
    for j in range(jmax):
        h = np.sqrt(2.0 * (j + phi) / lam)
        c = npts(np.mod(th - j * s, 1.0), h)
        new = (~done) & (c >= 1)
        E[new & (c >= 2)] = 1
        done |= new
        if done.all(): break
    E[(phi == 0) & (th == 0)] = 0
    return E

def E_at(rs, n, N):
    t = math.sqrt(n); G = rs * t; m0 = np.floor(G).astype(np.int64)
    phi = G - m0; th = ((m0 % n) * N % n) / n
    return edge(t ** 3 / rs, np.full(len(rs), N / n), phi, th)

def frozen_modes(n, N, K):
    out = []
    for k2 in range(0, K + 1):
        for k1 in range(-K, K + 1):
            if k1 == 0 and k2 == 0: continue
            A = k1 * n + k2 * N; M = A * A + k2 * k2
            if M % n: continue
            j2 = M // n; j = isqrt(j2)
            if j * j == j2: out.append((k1, k2))
    return out

def main(R, H, seed=95):
    t0 = time.time()
    tmax = (60.0 * R) ** (1 / 3); tnear = math.sqrt(2 * (R + H)) + 3
    T2 = int(tnear) + 1
    dirs = []
    for q in range(-T2, T2 + 1):
        for p in range(-T2, T2 + 1):
            n = q * q + p * p
            if n < 4 or gcd(abs(q), abs(p)) != 1: continue
            if n > tmax * tmax and not (min(abs(q), abs(p)) <= 3 and n <= tnear * tnear): continue
            dirs.append((q, p, n, (q * pow(p % n, -1, n)) % n))
    rs_int = np.arange(R, R + H, dtype=np.int64).astype(float)
    rng = np.random.default_rng(seed)
    S = rng.integers(16 * R * R, 16 * (R + H) ** 2, size=H)
    rs_rnd = np.sqrt(S.astype(float)) / 4
    w_int = rs_int ** (-2 / 3); w_rnd = rs_rnd ** (-2 / 3)
    Ks = [2, 4, 8, 16]
    cls = {K: dict(fro_int=0.0, fro_rnd=0.0, non_int=0.0, non_rnd=0.0, nfro=0) for K in Ks}
    pyth_int = pyth_rnd = 0.0; npy = 0
    tot_int = tot_rnd = 0.0
    for (q, p, n, N) in dirs:
        ei = (E_at(rs_int, n, N) * w_int).mean(); er = (E_at(rs_rnd, n, N) * w_rnd).mean()
        tot_int += ei; tot_rnd += er
        t = isqrt(n)
        if t * t == n:
            pyth_int += ei; pyth_rnd += er; npy += 1; continue
        fm = frozen_modes(n, N, 16)
        for K in Ks:
            if any(abs(k1) <= K and k2 <= K for k1, k2 in fm):
                cls[K]['fro_int'] += ei; cls[K]['fro_rnd'] += er; cls[K]['nfro'] += 1
            else:
                cls[K]['non_int'] += ei; cls[K]['non_rnd'] += er
    axis = -4 * float(w_int.mean())
    out = dict(R=R, H=H, ndir=len(dirs), npyth=npy, axis=axis,
               delta_model=axis + tot_int - tot_rnd, pyth=pyth_int - pyth_rnd,
               byK={K: dict(nfrozen=cls[K]['nfro'], frozen=cls[K]['fro_int'] - cls[K]['fro_rnd'],
                            nonfrozen=cls[K]['non_int'] - cls[K]['non_rnd']) for K in Ks},
               seconds=time.time() - t0)
    print(json.dumps(out, indent=1))
    json.dump(out, open('model95_%d_%d.json' % (R, H), 'w'), indent=1)

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
