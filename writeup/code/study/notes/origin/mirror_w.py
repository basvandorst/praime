#!/usr/bin/env python3
"""Weighted version: W(n) = w(n) w(n+h), w = rho / block density (Buchstab gradient removed).
E_0(h) = sum_n W(n) (g_h(n) - C(h));  E_gen(h) = sum_m rho_h(m) corrW(m);  M(h) = sum_m rho_h(m+h) convW(m).
D = sum_h sum_n W(n)^2 g_h(n).  Optional check of E_gen against a few far translates (pattern translated,
weights fixed).  Usage: mirror_w.py z X hstep [ntranslates]"""
import sys, time
import numpy as np
sys.path.insert(0, '.')
from mirror import primes_upto, pattern, C_of, rho

def block_weights(s, N, z, ratio=2 ** 0.5, minpop=60):
    """Local density of the pattern on [1, N]: geometric blocks [z*ratio^k, z*ratio^(k+1)), merged forward
    until each holds at least minpop rough numbers; d = 0 for n <= z (weight 0 there)."""
    d = np.zeros(N + 1)
    edges = [int(z) + 1]
    while edges[-1] < N + 1:
        edges.append(min(N + 1, int(round(edges[-1] * ratio)) + 1))
    i = 0
    while i < len(edges) - 1:
        j = i + 1
        while j < len(edges) - 1 and s[edges[i]:edges[j]].sum() < minpop:
            j += 1
        seg = s[edges[i]:edges[j]]
        d[edges[i]:edges[j]] = seg.mean() if len(seg) else 1.0
        i = j
    return d

def run(z, X, hstep, ntr=0):
    t0 = time.time()
    P = primes_upto(z); H = X // 2; hs = np.arange(2, H + 1, hstep)
    rho0 = float(np.prod(1 - 1 / P))
    s = pattern(2 * X + 2 * H + 8, P)
    dens = block_weights(s, X + H, z)          # local density on [1, X+H]
    w = np.zeros(X + H + 1); nz = dens > 0; w[nz] = rho0 / dens[nz]
    rng = np.random.default_rng(1)
    L = 1
    while L < 2 * X + 2: L *= 2
    E0 = np.zeros(len(hs)); Eg = np.zeros(len(hs)); M = np.zeros(len(hs)); D = np.zeros(len(hs))
    Etr = np.zeros(len(hs))
    ys = rng.integers(10 ** 12, 10 ** 13, ntr) if ntr else []
    tr_pat = []
    for y in ys:  # pattern of a far window, built directly from residues
        n = np.arange(int(y) + 1, int(y) + X + H + 2)
        t = np.ones(len(n), np.int8)
        for p in P: t[(n % p) == 0] = 0
        tr_pat.append(np.concatenate([[0], t]))
    for i, h in enumerate(hs):
        h = int(h); C = C_of(h, P)
        Wn = np.zeros(X + 1); Wn[1:] = w[1:X + 1] * w[1 + h:X + 1 + h]
        g = (s[1:X + 1] * s[1 + h:X + 1 + h]).astype(float)
        E0[i] = np.dot(Wn[1:], g - C)
        D[i] = np.dot(Wn[1:] ** 2, g)
        fW = np.fft.rfft(Wn, L)
        corr = np.fft.irfft(np.abs(fW) ** 2, L)          # corr[m] = sum_n W(n) W(n+m), m>=0 (and L-m)
        conv = np.fft.irfft(fW * fW, L)                   # conv[m] = sum_{n+n'=m} W(n)W(n')
        r = rho(h, 2 * X + h + 1, P)
        Eg[i] = r[0] * corr[0] + 2 * np.dot(r[1:X], corr[1:X])
        M[i] = np.dot(r[h + 2: h + 2 * X + 1], conv[2: 2 * X + 1])
        for t in tr_pat:
            gt = (t[1:X + 1] * t[1 + h:X + 1 + h]).astype(float)
            Etr[i] += np.dot(Wn[1:], gt - C) ** 2
    if ntr: Etr /= ntr
    cls3 = (hs % 3 == 0)
    print(f"z={z} X={X} u={np.log(X)/np.log(z):.2f} lags={len(hs)} step={hstep} rho={rho0:.4f} "
          f"window density/rho={s[1:X+1].mean()/rho0:.3f} blocks={len(np.unique(dens))}  [{time.time()-t0:.0f}s]")
    out = {}
    for name, mask in [("all", np.ones(len(hs), bool)), ("3 nmid h", ~cls3), ("3 mid h", cls3)]:
        d = D[mask].sum(); er = (E0[mask] ** 2).sum(); eg = Eg[mask].sum(); mm = M[mask].sum()
        line = (f"  {name:8s} e_gen={eg/d:.5f} e_ray={er/d:.5f} Delta/e_gen={(er-eg)/eg:+.4f} "
                f"Delta/D={100*(er-eg)/d:+.4f}% M/e_gen={mm/eg:+.4f} M/D={100*mm/d:+.4f}% M/Delta={mm/(er-eg):+.3f}")
        if ntr: line += f" | {ntr} translates e={Etr[mask].sum()/d:.5f}"
        print(line); out[name] = ((er - eg) / d, mm / d)
    SW = np.array([w[1:X + 1].dot(w[1 + int(h):X + 1 + int(h)]) for h in hs])
    Cs = np.array([C_of(int(h), P) for h in hs])
    for name, mask in [("all", np.ones(len(hs), bool)), ("3 nmid h", ~cls3), ("3 mid h", cls3)]:
        rel = E0[mask] / (SW[mask] * Cs[mask])
        print(f"  main-term bias {name:8s}: mean E_0/(sum W C) = {rel.mean():+.5f}  sd over lags {rel.std():.5f}")
    a, b = out["3 nmid h"], out["3 mid h"]
    print(f"  class weight (3 nmid h : 3 mid h): measured Delta/D {a[0]/b[0]:.3f}, mirror M/D {a[1]/b[1]:.3f}")
    sys.stdout.flush()

if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 0)
