"""Exact (not decoupled) four-point quadratic-character correction at q = 5, n >= q: the O(N^2) sum over shift pairs
(g, g2) with the exact singular-series factor of the primes of degree >= 2 and the cell four-point table.
  HL4_cell(X) = (q^{3q}/N^3) C4_{>=2} sum_{g,g2} S'_4(g,g2) C^X(r(g), r(g2)),   X = uniform (bar) or quadratic projection,
  S'_4 = prod_{P | g} F(2) prod_{P | g2} F(2) prod_{P | g2-g} F(3) prod_{P | g2+g} F(3) prod_{P | gcd} F(1)/(F(2)^2 F(3)^2),
  F(nu) = (1 - nu/|P|)/(1 - 4/|P|), primes P of degree 2..n-1 (degree >= n: C4 tail, nu = 4).
Gate: HL4_cell(bar) must equal fqr.c's HL4.  Output: exact (DeltaHL4 - lin)/HL4 against the decoupled value.
Usage: python3 charterm_exact.py q n logfile"""
import sys, re, functools
import numpy as np
from charterm import irreducibles, monic_digits

def main():
    q, n = int(sys.argv[1]), int(sys.argv[2]); N = q ** n; P = q ** np.arange(n); PQ = q ** np.arange(q)
    irr, ind = irreducibles(q, n); I = int(ind.sum())
    idx = np.arange(N); digits = (idx[:, None] // P) % q
    apow = np.array([[pow(a, k, q) for k in range(n)] for a in range(q)])
    r_all = (digits @ apow.T) % q; rflat = r_all @ PQ
    c_all = (r_all + np.array([pow(a, n, q) for a in range(q)])) % q
    nc = np.bincount(c_all[ind] @ PQ, minlength=q ** q).astype(float).reshape((q,) * q)
    Phi = (q - 1) ** q; nbar = I / Phi
    # quadratic projection (as in charterm.py)
    w = next(g for g in range(2, q) if len({pow(g, k, q) for k in range(q - 1)}) == q - 1)
    logt = {pow(w, j, q): j for j in range(q - 1)}; nz = np.array([logt[x] if x else -1 for x in range(q)])
    grids = np.meshgrid(*[np.arange(1, q)] * q, indexing='ij'); cell_nz = tuple(g.ravel() for g in grids); log_nz = tuple(nz[g.ravel()] for g in grids)
    Q = np.zeros((q - 1,) * q); Q[log_nz] = nc[cell_nz]; F = np.fft.fftn(Q)
    e = np.meshgrid(*[np.arange(q - 1)] * q, indexing='ij'); quad = functools.reduce(np.logical_and, [np.isin(ea, [0, (q - 1) // 2]) for ea in e])
    Qp = np.fft.ifftn(F * quad).real; nq = np.zeros((q,) * q); nq[cell_nz] = Qp[log_nz]
    v = np.array([q - 2 + (x == 0) for x in range(q)], dtype=float)
    mbar = np.zeros((q,) * q); mbar[cell_nz] = nbar
    Kbar = nbar ** 2 * functools.reduce(np.multiply.outer, [v] * q); Kq = np.fft.ifftn(np.abs(np.fft.fftn(nq)) ** 2).real
    epsq = (Kq / Kbar - 1).ravel()
    # four-point cell tables C(r, r2) = sum_c f(c) f(c+r) f(c+r2) f(c+r+r2): for each r, autocorrelation of f(c) f(c+r)
    M = q ** q
    def four_table(f):
        T = np.zeros((M, M)); Ff = f.ravel()
        shape = (q,) * q
        for r in range(M):
            rv = np.unravel_index(r, shape); h = f * np.roll(f, [-x for x in rv], axis=tuple(range(q)))
            T[r] = np.fft.ifftn(np.abs(np.fft.fftn(h)) ** 2).real.ravel()
        return T
    Cq = four_table(nq); Cbar = four_table(mbar)
    D = Cq - Cbar
    print(f"q {q} n {n} N {N} I {I}; tables done; sum_r,r2 Cbar = {Cbar.sum():.6e} = sum_r Kbar^2 {(Kbar ** 2).sum():.6e}; sum D = {D.sum():.6e}")
    # singular-series factors of the primes of degree 2..n-1 on all polynomials of degree < n (index < N)
    T2 = np.ones(N); T3 = np.ones(N); Gc = {}
    def F_(nu, nm): return (1 - nu / nm) / (1 - 4 / nm)
    for d in range(2, n):
        nm = float(q ** d); Mlist = []
        Mall = (np.arange(q ** (n - d))[:, None] // q ** np.arange(n - d)) % q          # all m of degree < n-d
        for Pd in irr[d]:
            prod = np.zeros((Mall.shape[0], n), dtype=np.int64)
            for j in range(d + 1): prod[:, j:j + n - d] += Mall * int(Pd[j])
            mult = (prod % q) @ P; mult = mult[mult != 0]
            T2[mult] *= F_(2, nm); T3[mult] *= F_(3, nm); Gc[(d, tuple(Pd))] = (mult, F_(1, nm) / (F_(2, nm) ** 2 * F_(3, nm) ** 2))
    # C4 tail over all degrees >= 2 (nu = 4)
    def pi_q(d):
        s = 0
        for e_ in range(1, d + 1):
            if d % e_: continue
            m = d // e_; x = m; mu = 1; p = 2
            while p * p <= x:
                if x % p == 0:
                    x //= p
                    if x % p == 0: mu = 0; break
                    mu = -mu
                p += 1
            if mu and x > 1: mu = -mu
            s += mu * q ** e_
        return s // d
    lC4 = 0.0
    for d in range(2, 200):
        nm = float(q) ** d
        if nm > 1e12: break
        lC4 += pi_q(d) * np.log1p((-6 * nm * nm + 4 * nm - 1) / (nm - 1) ** 4)   # (1-4/nm)/(1-1/nm)^4 = 1 + z4, as fqr.c
    C4 = np.exp(lC4); pref = q ** (3 * q) / N ** 3 * C4
    # the O(N^2) sums, chunked over g: add/sub index tables per chunk via digits
    tot_bar = 0.0; tot_D = 0.0; tot_lin = 0.0
    ones = np.ones(N)
    for g in range(1, N):
        dg = digits[g]
        add = ((digits + dg) % q) @ P; sub = ((digits - dg) % q) @ P
        w4 = T2[g] * T2 * T3[sub] * T3[add]
        w4[0] = 0; w4[g] = 0; w4[((-dg) % q) @ P] = 0          # g2 not in {0, g, -g}, as fqr.c
        r = rflat[g]; rr = rflat
        cb = Cbar[r, rr]; dd = D[r, rr]
        tot_bar += (w4 * cb).sum(); tot_D += (w4 * dd).sum()
        tot_lin += (w4 * cb * (2 * epsq[r] + 2 * epsq[rr] + epsq[rflat[add]] + epsq[rflat[sub]])).sum()
    # gcd correction: pairs with a common prime factor of degree >= 2
    for (d, Pd), (mult, gfac) in Gc.items():
        for g in mult:
            dg = digits[g]; add = ((digits[mult] + dg) % q) @ P; sub = ((digits[mult] - dg) % q) @ P
            w4 = T2[g] * T2[mult] * T3[sub] * T3[add] * (gfac - 1); w4[mult == g] = 0
            r = rflat[g]; rr = rflat[mult]; cb = Cbar[r, rr]
            tot_bar += (w4 * cb).sum(); tot_D += (w4 * D[r, rr]).sum()
            tot_lin += (w4 * cb * (2 * epsq[r] + 2 * epsq[rr] + epsq[rflat[add]] + epsq[rflat[sub]])).sum()
    HL4x = pref * tot_bar
    txt = open(sys.argv[3]).read(); m = re.search(rf"q {q} n {n} N {N} I {I}.*?HL4sumS4 \S+ HL4 (\S+).*?r_K (\S+).*?sd_blk (\S+)", txt, re.S)
    HL4, rK, sd = float(m[1]), float(m[2]), float(m[3]); u = N * I * I / HL4
    dH = tot_D / tot_bar; lin = tot_lin / tot_bar
    print(f"gate: HL4 exact cell sum {HL4x:.6e} vs fqr.c HL4 {HL4:.6e} (ratio {HL4x / HL4:.6f})")
    print(f"exact: DeltaHL4/HL4 = {dH:+.4e}; lin/HL4 = {lin:+.4e}; beyond superposition {dH - lin:+.4e}; Delta phi = {(N / u) * (dH - lin):+.4f}")
    Zbar = (Kbar ** 2).sum(); Wd = nbar ** 4 * functools.reduce(np.multiply.outer, [np.array([sum(v[(2 * x + rho) % q] for x in range(1, q) if (x + rho) % q) for rho in range(q)], dtype=float)] * q)
    dHd = ((Kq ** 2).sum() - Zbar) / Zbar; lind = (4 * (Kbar ** 2 * epsq.reshape(Kbar.shape)).sum() + 2 * (Wd * epsq.reshape(Kbar.shape)).sum()) / Zbar
    print(f"decoupled: DeltaHL4/HL4 = {dHd:+.4e}; lin/HL4 = {lind:+.4e}; beyond superposition {dHd - lind:+.4e}; Delta phi = {(N / u) * (dHd - lind):+.4f}")

if __name__ == "__main__":
    main()
