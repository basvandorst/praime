"""The character term of the shifted pair and four-point statistics in F_q[t], and its subtraction from phi(q, n).

Cells: residues of a monic degree-n polynomial u modulo t^q - t, i.e. the vector (u(a))_{a in F_q}; irreducibles sit in
the (q-1)^q cells with all coordinates nonzero.  n_c = number of irreducibles in cell c.  Hardy-Littlewood treats the
cells as uniform (n_c = nbar = I/(q-1)^q); the character sums S_chi = sum_c n_c chi(c) over the (q-1)^q characters of
(F_q^*)^q (products of characters of F_q^* mod each linear prime) are the Fourier coefficients of n_c.  The quadratic
projection n^q_c keeps the trivial and the 2^q - 1 quadratic characters chi_S (PHIQ_22DEC.md).

Decoupled formulas (valid when every residue vector r is hit by the same number N/q^q of shifts g, i.e. n >= q, and
the quadratic structure is independent of the divisibility of g by primes of degree >= 2; both checked below):
  pair level:  eps^q(r) = K^q(r)/Kbar(r) - 1,  K^q(r) = sum_c n^q_c n^q_{c+r},  Kbar(r) = nbar^2 prod_a (q - 2 + [r_a = 0])
  four-point:  DeltaHL4/HL4 = (sum_r K^q(r)^2 - sum_r Kbar(r)^2) / sum_r Kbar(r)^2
  superposition of a pair excess e(r):  lin(e)/HL4 = (4 sum_r Kbar^2 e + 2 sum_r Wdiag e) / sum_r Kbar^2,
       Wdiag(r) = sum_c mbar_c mbar_{c+r} (mbar*mbar)(2c + r)  (product form over the coordinates)
  corrected residual: rho' = rho - DeltaHL4 + lin(eps^q),  phi' = phi + (DeltaHL4 - lin(eps^q)) / I^2.
Usage: python3 charterm.py q n rowsfile  (prints gates, the pair-level class profile and the four-point correction)."""
import sys, re, functools
import numpy as np

def monic_digits(q, d):
    """All monic polynomials of degree d as digit arrays (q^d, d+1), low to high, last column 1."""
    idx = np.arange(q ** d)
    D = (idx[:, None] // q ** np.arange(d)) % q
    return np.concatenate([D, np.ones((q ** d, 1), dtype=D.dtype)], axis=1)

def irreducibles(q, n):
    """Digit arrays of the monic irreducibles of degree 1..n-1 and the indicator (over indices) at degree n."""
    irr = {}
    for d in range(1, n + 1):
        comp = np.zeros(q ** d, dtype=bool)
        for e in range(1, d // 2 + 1):
            M = monic_digits(q, d - e)                      # (q^(d-e), d-e+1)
            for P in irr[e]:                                # P: (e+1,)
                prod = np.zeros((M.shape[0], d + 1), dtype=np.int64)
                for j in range(e + 1):
                    prod[:, j:j + d - e + 1] += M * int(P[j])
                prod %= q
                comp[prod[:, :d] @ (q ** np.arange(d))] = True
        if d < n:
            irr[d] = monic_digits(q, d)[~comp]
        else:
            ind = ~comp
    return irr, ind

def main():
    q, n = int(sys.argv[1]), int(sys.argv[2]); rowsfile = sys.argv[3] if len(sys.argv) > 3 else None
    N = q ** n; P = q ** np.arange(n); PQ = q ** np.arange(q)
    irr, ind = irreducibles(q, n)
    I = int(ind.sum())
    idx = np.arange(N); digits = (idx[:, None] // P) % q
    apow = np.array([[pow(a, k, q) for k in range(n)] for a in range(q)])      # (q, n)
    # residue vectors of shifts g (degree < n) and cells of monic u (degree n)
    r_all = (digits @ apow.T) % q                                              # (N, q): r_a(g)
    c_all = (r_all + np.array([pow(a, n, q) for a in range(q)])) % q            # (N, q): u(a) for monic u
    rflat = r_all @ PQ; klin = (r_all == 0).sum(1)
    cflat = c_all[ind] @ PQ
    nc = np.bincount(cflat, minlength=q ** q).astype(float).reshape((q,) * q)
    Phi = (q - 1) ** q; nbar = I / Phi
    cover = np.bincount(rflat, minlength=q ** q)
    print(f"q {q} n {n} N {N} I {I} cells {Phi} nbar {nbar:.3f} coverage of residue vectors by g: "
          f"{'uniform ' + str(cover[0]) if cover.min() == cover.max() else 'NON-UNIFORM (n < q): decoupled sums do not apply'}")
    # per-linear-prime marginals (layer-1 check) and cell variance
    marg = [np.bincount(c_all[ind][:, a], minlength=q).tolist() for a in range(q)]
    print("  marginals per linear prime:", marg[0], "(all a equal)" if all(m == marg[0] for m in marg) else marg)
    # Fourier over (F_q^*)^q: generator
    w = next(g for g in range(2, q) if len({pow(g, k, q) for k in range(q - 1)}) == q - 1) if q > 3 else 2
    logt = {pow(w, j, q): j for j in range(q - 1)}
    nz = np.array([logt[x] if x else -1 for x in range(q)])
    # coordinates of nonzero cells in the (q-1)^q array
    grids = np.meshgrid(*[np.arange(1, q)] * q, indexing='ij')
    cell_nz = tuple(g.ravel() for g in grids)                                 # tuple of q index arrays into (q,)*q
    log_nz = tuple(nz[g.ravel()] for g in grids)
    Q = np.zeros((q - 1,) * q); Q[log_nz] = nc[cell_nz]
    F = np.fft.fftn(Q)
    # masks: quadratic characters e_a in {0, (q-1)/2}
    e = np.meshgrid(*[np.arange(q - 1)] * q, indexing='ij')
    quad = functools.reduce(np.logical_and, [np.isin(ea, [0, (q - 1) // 2]) for ea in e])
    support = functools.reduce(np.add, [(ea != 0).astype(int) for ea in e])
    def project(mask):
        Qp = np.fft.ifftn(F * mask).real
        arr = np.zeros((q,) * q); arr[cell_nz] = Qp[log_nz]; return arr
    def autocorr(arr):
        FA = np.fft.fftn(arr); return np.fft.ifftn(FA * np.conj(FA)).real
    v = np.array([q - 2 + (x == 0) for x in range(q)], dtype=float)
    wv = np.array([sum(v[(2 * x + rho) % q] for x in range(1, q) if (x + rho) % q) for rho in range(q)], dtype=float)
    outer = lambda vec: functools.reduce(np.multiply.outer, [vec] * q)
    Kbar = nbar ** 2 * outer(v); Wd = nbar ** 4 * outer(wv)
    Zbar = (Kbar ** 2).sum()
    # power sums: fraction of the cell variance in the quadratic characters and in the characters of support <= 2
    var_all = (np.abs(F) ** 2)[~(support == 0)].sum(); var_q = (np.abs(F) ** 2)[quad & (support > 0)].sum()
    print(f"  cell variance sum_c (n_c - nbar)^2 = {var_all / Phi:.1f} (Poisson {I:.0f}); quadratic share {var_q / var_all:.3f}; "
          f"support<=2 share {(np.abs(F) ** 2)[(support > 0) & (support <= 2)].sum() / var_all:.3f}")
    # measured pair counts for all g (FFT over Z_q^n) and S(g) from the rows file (S(cg) = S(g))
    FI = np.fft.fftn(ind.astype(float).reshape((q,) * n)); A = np.rint(np.fft.ifftn(np.abs(FI) ** 2).real).ravel()
    base = I * I / N
    S = None
    if rowsfile:
        rows = np.loadtxt(rowsfile); gm = rows[:, 0].astype(int); Sm = rows[:, 2]
        S = np.zeros(N); dg = digits[gm]
        for c in range(1, q):
            S[((dg * c) % q) @ P] = Sm
        Am = A[gm]; print(f"  gate: rows A(g) == fft A(g) at monic g: {np.all(Am == rows[:, 3])}; sum_g S = {S.sum():.4f} vs N - 1/(q-1) = {N - 1 / (q - 1):.4f}")
    # ---- projections and the four-point correction
    results = {}
    for name, mask in [("quadratic", quad), ("all cells", np.ones_like(quad))]:
        nq = project(mask); Kq = autocorr(nq); epsq = Kq / Kbar - 1
        dHL4 = ((Kq ** 2).sum() - Zbar) / Zbar
        lin = (4 * (Kbar ** 2 * epsq).sum() + 2 * (Wd * epsq).sum()) / Zbar
        results[name] = (dHL4, lin, epsq)
        print(f"  [{name}] sum n^q = {nq.sum():.1f}; DeltaHL4/HL4 = {dHL4:+.4e}; lin(eps^q)/HL4 = {lin:+.4e}; "
              f"beyond superposition (DeltaHL4 - lin)/HL4 = {dHL4 - lin:+.4e}")
    # ---- pair-level class profile: measured E/base per k_lin against the quadratic prediction eps^q S
    if S is not None:
        gnz = idx != 0; E = A - base * S
        epsm = np.where(S > 0, A / np.where(S > 0, base * S, 1) - 1, 0.0)
        print("  pair level, per k_lin: shifts | measured sum E/base | quadratic cell prediction sum eps^q S | all-cell prediction")
        for k in range(q + 1):
            sel = gnz & (klin == k)
            if not sel.any(): continue
            print(f"    k={k}: {sel.sum():7d} | {E[sel].sum() / base:+8.4f} | {(results['quadratic'][2].ravel()[rflat[sel]] * S[sel]).sum():+8.4f} | "
                  f"{(results['all cells'][2].ravel()[rflat[sel]] * S[sel]).sum():+8.4f}")
        # decoupling check: superposition functional on the cell-averaged measured eps against c_K of fqr.c
        num = np.bincount(rflat[gnz], weights=epsm[gnz] * S[gnz], minlength=q ** q); den = np.bincount(rflat[gnz], weights=S[gnz], minlength=q ** q)
        ebar = np.where(den > 0, num / np.where(den > 0, den, 1), 0).reshape((q,) * q)
        Lm = (4 * (Kbar ** 2 * ebar).sum() + 2 * (Wd * ebar).sum()) / Zbar
        print(f"  decoupling check: N * lin(cell-averaged measured eps)/HL4 = {N * Lm:.4f}  (compare c_K = 2 lam_tw_ex + lam_diag of fqr.c)")
    # ---- phi correction needs HL4 and r_K: read from the log if given as 4th argument
    if len(sys.argv) > 4:
        txt = open(sys.argv[4]).read()
        m = re.search(rf"q {q} n {n} N {N} I {I}.*?HL4sumS4 \S+ HL4 (\S+).*?r_K (\S+).*?sd_blk (\S+)", txt, re.S)
        HL4, rK, sd = float(m[1]), float(m[2]), float(m[3])
        u = N * I * I / HL4; phi = -rK / u; sdphi = sd / u
        print(f"  phi = {phi:+.4f} +- {sdphi:.4f} (r_K {rK:+.4f}, u {u:.2f})")
        for name in results:
            dHL4, lin, _ = results[name]
            dphi = (N / u) * (dHL4 - lin)
            print(f"  [{name}] correction Delta phi = {dphi:+.4f} -> phi' = {phi + dphi:+.4f} +- {sdphi:.4f}   (Delta r_K = {-N * (dHL4 - lin):+.4f})")

if __name__ == "__main__":
    main()
