"""Fourier (additive-character) reading of the shifted four-point statistic in F_q[t].

Setting (fqr.c): monic u of degree n over F_q, N = q^n, X = irreducible indicator, A(g) = #{u : u, u+g irr}.
Additive characters psi_b(u) = e(sum_k b_k u_k / q), b in F_q^n; F(psi) = sum_u X(u) psi(u); P = |F|^2 = FT(A).
Exact identities used (all checked numerically below):
  sum_g A(g)^2 = (1/N) sum_psi P^2                                   (Parseval)
  nd = sum_g A(g)^2 - (2 I^2 - I) - 2 T3     (fqr.c's non-degenerate parallelogram count; T3 = 3-AP triples)
  rho = nd - HL4 - lin,  phi = -sum rho / sum_{g != 0} base S(g)      (X33's residual, Poisson units)
Bookkeeping: with A = base S + E on g != 0,
  rho = sum E^2 + [2 sum bS E - lin_g] - lin_other - 2 (T3 - T3_HL) + [sum b^2 S^2 - I^2 + I - HL4 - 2 T3_HL]
where lin_g = own-pair superposition (2 eps(g) on the two g-pairs) and lin_other = the other four pairs.
Lemma (proved in FOURIER_22DEC.md): the average over g2 of the local S_4 factor of {0,g,g2,g+g2} equals the local
S_2(g)^2 factor at every prime, so sum_{g2} HL4(g,g2) -> b^2 S(g)^2: HL predicts zero variance of the pair counts
at leading order, and the four-point statistic is a test of the empirical variance sum E^2 against the superposition
of the mean pair excess (sum rule).  The Fourier split: sum E^2 = (1/N) sum_psi (P - P0)^2 by conductor degree of psi;
lin_other is a major-arc (small conductor) functional.

Conductor degree of psi_b: minimal d such that psi_b is a function of u mod m for some monic m of degree d
(b annihilates m F_q[t]_{<n-d}); unique m when 2d <= n.

Inputs: fqr.c's out_q_n.txt (HL4, lam_tw_ex, lam_diag, r_K) and rows_q_n.txt (per shift: g j S A rho hl lin).
Run: python3 fourier4.py q n [rowsfile] [outfile]   (scratch copies allowed).  Memory ~ 30 N bytes.
"""
import sys, itertools, numpy as np
from math import log, exp

def main(q, n, rowsfile, outfile):
    N = q ** n
    pw = q ** np.arange(n)
    # ---- digit table and multiplication helpers
    idx = np.arange(N)
    dig = (idx[:, None] // pw[None, :]) % q                       # N x n digits of u (low -> high), leading 1 implicit
    def to_idx(d):  # d: (..., L) digits, L <= n
        return (d * pw[:d.shape[-1]]).sum(-1)
    # irreducibles by degree (digits of monic P of degree d: low d digits, leading 1)
    def mult_mark(Pd, d, L, arr, val, monic=False):
        """multiples P*w of monic P (digits Pd, degree d): monic=True -> w monic of degree L-d (product of degree L,
        index = low L digits); monic=False -> all w with deg w < L-d, w = 0 included (products of degree < L)."""
        if monic:
            W = np.array(list(itertools.product(range(q), repeat=L - d)), dtype=np.int64).reshape(-1, L - d)
            W = np.concatenate([W, np.ones((len(W), 1), dtype=np.int64)], 1)
        else:
            W = np.array(list(itertools.product(range(q), repeat=L - d)), dtype=np.int64).reshape(-1, L - d)
        prod = np.zeros((len(W), L + 1), dtype=np.int64)
        for k in range(d + 1):
            if Pd[k]: prod[:, k:k + W.shape[1]] += Pd[k] * W
        prod %= q
        ii = to_idx(prod[:, :L])
        if val is None: arr[ii] = 1
        elif val == 'idx': return ii
        else: arr[ii] *= val
    irr = {}
    for d in range(1, n // 2 + 1):
        comp = np.zeros(q ** d, dtype=np.int8)
        for e in range(1, d // 2 + 1):
            for P in irr[e]:
                mult_mark(P, e, d, comp, None, monic=True)
        lst = []
        for j in np.nonzero(comp == 0)[0]:
            lst.append([(j // q ** k) % q for k in range(d)] + [1])
        irr[d] = lst
    comp = np.zeros(N, dtype=np.int8)
    for d in range(1, n // 2 + 1):
        for P in irr[d]:
            mult_mark(P, d, n, comp, None, monic=True)
    X = (comp == 0).astype(np.float64)
    I = int(X.sum())
    # ---- FFT over Z_q^n: axis k <-> digit k
    Xt = X.reshape((q,) * n)                                     # index u = sum d_k q^k: last axis = digit 0
    F = np.fft.fftn(Xt).ravel()
    P = (F.real ** 2 + F.imag ** 2)
    Acomplex = np.fft.ifftn(P.reshape((q,) * n)).ravel()
    A = np.rint(Acomplex.real).astype(np.int64)                   # A(g) = #{u: u, u+g irr}   (g = sum of digits)
    assert A[0] == I and abs(P.sum() - N * I) < 1e-3 * N * I
    # ---- singular series S(g), all g != 0, primes of degree <= n-1 exactly, tail closed form
    def pi_q(d):
        s = 0
        for e in range(1, d + 1):
            if d % e: continue
            m = d // e; x = m; mu = 1; p = 2
            while p * p <= x:
                if x % p == 0:
                    x //= p
                    if x % p == 0: mu = 0; break
                    mu = -mu
                p += 1
            if mu and x > 1: mu = -mu
            s += mu * q ** e
        return s // d
    # irreducibles of degree up to n-1 needed for S; extend lists
    for d in range(n // 2 + 1, n):
        comp_d = np.zeros(q ** d, dtype=np.int8)
        for e in range(1, d // 2 + 1):
            for Pp in irr[e]:
                mult_mark(Pp, e, d, comp_d, None, monic=True)
        irr[d] = [[(j // q ** k) % q for k in range(d)] + [1] for j in np.nonzero(comp_d == 0)[0]]
    S = np.ones(N)
    S3 = np.ones(N)          # 3-AP {0, g, 2g} singular series (q odd): nu = 1 if P | g else 3
    for d in range(1, n):
        Pn = float(q) ** d
        f_div, f_not = (1 - 1 / Pn) / (1 - 1 / Pn) ** 2, (1 - 2 / Pn) / (1 - 1 / Pn) ** 2
        g_div, g_not = (1 - 1 / Pn) / (1 - 1 / Pn) ** 3, (1 - 3 / Pn) / (1 - 1 / Pn) ** 3
        S *= f_not ** len(irr[d]); S3 *= 1.0
        for Pp in irr[d]:
            ii = mult_mark(Pp, d, n, S, 'idx')
            S[ii] *= f_div / f_not
            mask = np.zeros(N, dtype=bool); mask[ii] = True
            S3 = np.where(mask, S3 * g_div, S3 * g_not)
    tail2 = tail3 = 1.0
    for d in range(n, 120):
        Pn = float(q) ** d
        tail2 *= (1 - 1 / (Pn - 1) ** 2) ** pi_q(d)
        tail3 *= ((1 - 3 / Pn) / (1 - 1 / Pn) ** 3) ** pi_q(d)
    S *= tail2; S3 *= tail3; S[0] = 0; S3[0] = 0
    base = I * I / N
    AHL = base * S; AHL[0] = I
    E = A - AHL                                                    # E(0) = 0
    P0 = np.fft.fftn(AHL.reshape((q,) * n)).ravel().real          # FT of the HL pair function (real: AHL even)
    Pz = P - P0
    # ---- triples T3 = sum_{g != 0} #{u: u, u+g, u+2g irr} via convolution, and T3_HL
    inv2 = (q + 1) // 2
    C = np.rint(np.fft.ifftn((F * F).reshape((q,) * n)).ravel().real)      # C(s) = #{(u,w) irr: u + w = s}
    half = to_idx((dig * inv2) % q)                                           # index of s/2
    T3 = int((C * X[half]).sum()) - I
    T3_HL = (I ** 3 / N ** 2) * S3.sum()
    # ---- conductor degree of every psi_b = linear complexity of the digit sequence b_0..b_{n-1}
    # (psi_b factors through u mod m, deg m = d, iff sum_k m_k b_{j+k} = 0 for j < n-d: a linear recurrence with
    # characteristic polynomial m; the minimal d is the linear complexity, Berlekamp-Massey over F_q)
    inv = [0] + [pow(a, q - 2, q) for a in range(1, q)]
    def lincomp(seq):
        C = [1]; B = [1]; L = 0; m = 1; b = 1
        for i, s_i in enumerate(seq):
            dlt = s_i
            for k in range(1, L + 1):
                dlt = (dlt + C[k] * seq[i - k]) % q
            if dlt == 0:
                m += 1; continue
            T = C[:]
            coef = (dlt * inv[b]) % q
            if len(C) < len(B) + m: C += [0] * (len(B) + m - len(C))
            for k in range(len(B)):
                C[k + m] = (C[k + m] - coef * B[k]) % q
            if 2 * L <= i:
                L = i + 1 - L; B = T; b = dlt; m = 1
            else:
                m += 1
        return L
    digl = dig.tolist()
    cond = np.array([lincomp(row) for row in digl], dtype=np.int16)
    cond[0] = 0
    assert (cond < 99).all(), "some character without conductor <= dmax"
    # ---- per conductor class table
    lines = []
    lines.append(f"q {q} n {n} N {N} I {I} base {base:.6f} sumbS {AHL[1:].sum():.4f} T3 {T3} T3_HL {T3_HL:.3f} "
                 f"sumA2 {int((A.astype(np.float64)**2).sum())} sumE2 {float((E**2).sum()):.3f} "
                 f"sumb2S2 {float((AHL[1:]**2).sum()):.3f} 2sumbSE {float(2*(AHL[1:]*E[1:]).sum()):.3f}")
    lines.append("cond  count   sumP/(N I)   sumP0/(N I)   sumPz2/N   sumP2/N   sumP0^2/N  <P^2>/<P>^2  <Pz^2>/<P>^2")
    for d in sorted(set(cond.tolist())):
        sel = cond == d; c = int(sel.sum())
        sP, sP0, sPz2, sP2, sP02 = P[sel].sum(), P0[sel].sum(), (Pz[sel] ** 2).sum(), (P[sel] ** 2).sum(), (P0[sel] ** 2).sum()
        mp = P[sel].mean(); R = (P[sel] ** 2).mean() / mp ** 2 if mp != 0 else float('nan'); Rz = (Pz[sel] ** 2).mean() / mp ** 2 if mp != 0 else float('nan')
        lines.append(f"{d:4d} {c:7d} {sP/(N*I):12.6f} {sP0/(N*I):12.6f} {sPz2/N:11.3f} {sP2/N:12.1f} {sP02/N:12.1f} {R:9.4f} {Rz:9.4f}")
    # ---- bookkeeping with fqr's rows (hl, lin per representative g with leading digit 1; hl, lin include the q-1 multiples)
    if rowsfile:
        R = np.loadtxt(rowsfile)
        g = R[:, 0].astype(np.int64); Srow = R[:, 2]; Arow = R[:, 3]; rho = R[:, 4]; hl = R[:, 5]; lin = R[:, 6]
        assert np.allclose(Arow, A[g]) and np.allclose(Srow, S[g], rtol=1e-6)
        # eps summed over the scalar multiples c g, c = 1..q-1
        eps = np.zeros(N); eps[1:] = E[1:] / AHL[1:]
        esym = np.zeros(len(g))
        for c in range(1, q):
            cg = to_idx((dig[g] * c) % q); esym += eps[cg]
        lin_g = 2 * (hl / (q - 1)) * esym            # own-pair superposition: 2 eps on both g-pairs, per multiple
        lin_other = lin - lin_g
        HL4 = hl.sum(); LIN = lin.sum(); RHO = rho.sum()
        sumbS = AHL[1:].sum()
        E2 = float((E ** 2).sum()); cross = float(2 * (AHL[1:] * E[1:]).sum()) - lin_g.sum()
        tailterm = float((AHL[1:] ** 2).sum()) - I * I + I - HL4 - 2 * T3_HL
        recon = E2 + cross - lin_other.sum() - 2 * (T3 - T3_HL) + tailterm
        lines.append(f"rows: HL4 {HL4:.3f} lin {LIN:.3f} lin_g {lin_g.sum():.3f} lin_other {lin_other.sum():.3f} "
                     f"rho {RHO:.3f} recon {recon:.3f} r_K {N*RHO/HL4:.6f}")
        lines.append("Poisson units (/ sum base S): " + "  ".join(f"{k} {v/sumbS:+.5f}" for k, v in [
            ("sumE2", E2), ("cross", cross), ("-lin_other", -lin_other.sum()), ("-2dT3", -2 * (T3 - T3_HL)),
            ("tail", tailterm), ("rho", RHO), ("phi", -RHO)]))
        # Fourier split of sum E^2 in Poisson units by conductor class
        parts = []
        for d in sorted(set(cond.tolist())):
            sel = cond == d
            parts.append(f"{d}:{(Pz[sel]**2).sum()/N/sumbS:+.5f}")
        lines.append("sumE2 by conductor degree (Poisson units): " + " ".join(parts))
        # lin_other in Fourier: it is sum_g w(g) with w a smooth (major-arc) weight; its transform content:
        W = np.zeros(N);
        for c in range(1, q):
            cg = to_idx((dig[g] * c) % q); W[cg] = lin_other / (q - 1)
        Wt = np.fft.fftn(W.reshape((q,) * n)).ravel()
        parts = []
        for d in sorted(set(cond.tolist())):
            sel = cond == d
            parts.append(f"{d}:{(np.abs(Wt[sel])**2).sum()/N/ (np.abs(Wt)**2).sum()*N:+.5f}")
        lines.append("share of |FT(lin_other)|^2 by conductor degree: " + " ".join(parts))
    out = "\n".join(lines)
    print(out)
    if outfile:
        open(outfile, "w").write(out + "\n")

if __name__ == "__main__":
    q, n = int(sys.argv[1]), int(sys.argv[2])
    rows = sys.argv[3] if len(sys.argv) > 3 else None
    outf = sys.argv[4] if len(sys.argv) > 4 else None
    main(q, n, rows, outf)
