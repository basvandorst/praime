"""All additive characters at once, through the family of Dirichlet characters mod t^k (MS_22DEC.md, section 2).

Every additive character of V = F_q^n is psi_a(g) = e_q([a g mod t^n]_{n-1}) for a unique a mod t^n (a_j = b_{n-1-j}).
Write a = t^v a' with a' a unit mod t^k, k = n - v.  Then psi_a(g) = e_q([a' g mod t^k]_{k-1}) and, exactly,
    F(psi_a) = (1/Phi_k) sum_{chi mod t^k} chi(a') G(chi) pi_n(chi),     Phi_k = (q-1) q^(k-1),
so the class v (all units a' mod t^k) is one family of Dirichlet characters, and with x_chi = sum_{a'} conj(chi)(a') F(psi_a)
(= G(chi) pi_n(chi)):
    sum_{a'} P^2 = (1/Phi^3) sum_{chi1 chi2 = chi3 chi4} x1 x2 conj(x3 x4).
Null (independent phases per conjugate pair, exact amplitudes): pairings {chi1,chi2} = {chi3,chi4} plus the conjugate
pairs chi2 = conj chi1, chi4 = conj chi3, by inclusion-exclusion:
    NULL = (2 s2^2 + s2m^2 - 3 s4 + s4r) / Phi^3,  s2 = sum |x|^2, s4 = sum |x|^4, s2m = sum chi(-1) |x|^2, s4r = sum_{chi real} |x|^4.
CONN = sum P^2 - NULL is the connected four-character term of the family.  Unit group: F_q^* x U_1 with
U_1 = prod_{p !| i} <1 + t^i> (q = p prime; checked by counting), so x_chi is a multi-dimensional FFT over the exponents.

Run: python3 ms_tk.py q n [outfile]   (q prime)
"""
import sys, itertools, numpy as np

def main(q, n, outfile=None):
    N = q ** n
    pw = q ** np.arange(n)
    idx = np.arange(N)
    dig = (idx[:, None] // pw[None, :]) % q
    def to_idx(dg):
        return (dg * pw[:dg.shape[-1]]).sum(-1)
    def mult_mark(Pd, d, L, arr, val, monic=False):
        if monic:
            W = np.array(list(itertools.product(range(q), repeat=L - d)), dtype=np.int64).reshape(q ** (L - d), L - d)
            W = np.concatenate([W, np.ones((len(W), 1), dtype=np.int64)], 1)
        else:
            W = np.array(list(itertools.product(range(q), repeat=L - d)), dtype=np.int64).reshape(q ** (L - d), L - d)
        prod = np.zeros((len(W), L + 1), dtype=np.int64)
        for k in range(d + 1):
            if Pd[k]: prod[:, k:k + W.shape[1]] += Pd[k] * W
        prod %= q
        ii = to_idx(prod[:, :L])
        if val is None: arr[ii] = 1
        else: return ii
    irr = {}
    for d in range(1, n):
        comp = np.zeros(q ** d, dtype=np.int8)
        for e in range(1, d // 2 + 1):
            for Pp in irr[e]:
                mult_mark(Pp, e, d, comp, None, monic=True)
        irr[d] = [[(j // q ** k) % q for k in range(d)] + [1] for j in np.nonzero(comp == 0)[0]]
    comp = np.zeros(N, dtype=np.int8)
    for d in range(1, n // 2 + 1):
        for Pp in irr[d]:
            mult_mark(Pp, d, n, comp, None, monic=True)
    X = (comp == 0).astype(np.float64); I = int(X.sum())
    Fv = np.fft.fftn(X.reshape((q,) * n)).ravel()
    P = Fv.real ** 2 + Fv.imag ** 2
    def pi_q(d):
        s = 0
        for e in range(1, d + 1):
            if d % e: continue
            m_ = d // e; x = m_; mu = 1; p = 2
            while p * p <= x:
                if x % p == 0:
                    x //= p
                    if x % p == 0: mu = 0; break
                    mu = -mu
                p += 1
            if mu and x > 1: mu = -mu
            s += mu * q ** e
        return s // d
    S = np.ones(N)
    for d in range(1, n):
        Pn = float(q) ** d
        f_div, f_not = (1 - 1 / Pn) / (1 - 1 / Pn) ** 2, (1 - 2 / Pn) / (1 - 1 / Pn) ** 2
        S *= f_not ** len(irr[d])
        for Pp in irr[d]:
            ii = mult_mark(Pp, d, n, S, 'idx')
            S[ii] *= f_div / f_not
    tail2 = 1.0
    for d in range(n, 120):
        tail2 *= (1 - 1 / (float(q) ** d - 1) ** 2) ** pi_q(d)
    S *= tail2; S[0] = 0
    b = I * I / N
    AHL = b * S; AHL[0] = I
    Z = AHL[1:].sum()
    P0 = np.fft.fftn(AHL.reshape((q,) * n)).ravel().real
    A = np.rint(np.fft.ifftn(P.reshape((q,) * n)).ravel().real)
    E2_total = float(((A - AHL)[1:] ** 2).sum())
    # primitive root mod q
    g0 = next(g for g in range(2, q) if len({pow(g, e, q) for e in range(q - 1)}) == q - 1) if q > 2 else 1
    dlog = {pow(g0, e, q): e for e in range(q - 1)}
    out = []
    def pr(s):
        print(s); out.append(s)
    pr(f"q {q} n {n} N {N} I {I} Z {Z:.3f} sumE2/Z {E2_total/Z:+.5f} (1/N)sumP^2/Z {float((P**2).sum())/N/Z:.4f} phi-side check: sum_g A^2 = {int((A**2).sum())}")
    pr(" v  k   Phi     sumP/(NI)   E2meas     | fourth/N/Z: total      null       conn(conj)   pairing-only conn | gates")
    totc = 0.0; totE2 = 0.0; totp = 0.0
    for v in range(0, n):
        k = n - v
        Phi = (q - 1) * q ** (k - 1)
        # units mod t^k: residues of degree < k with r_0 != 0; multiplication mod t^k = truncated convolution
        R = q ** k
        rdig = (np.arange(R)[:, None] // (q ** np.arange(k))[None, :]) % q
        def mul(x, y):          # x, y: digit arrays (..., k)
            out_ = np.zeros(x.shape[:-1] + (k,), dtype=np.int64)
            for i in range(k):
                for j in range(k - i):
                    out_[..., i + j] += x[..., i] * y[..., j]
            return out_ % q
        # U_1 generators 1 + t^i, p !| i; orders p^{m_i}, m_i = min m with i p^m >= k
        gens = [i for i in range(1, k) if i % q]
        orders = []
        for i in gens:
            m_ = 0
            while i * q ** m_ < k: m_ += 1
            orders.append(q ** m_)
        # exponent coordinates of every unit: e0 (F_q^*), e_i for the generators; build U_1 by products
        shape = (q - 1,) + tuple(orders)
        coord_of = -np.ones((R, 1 + len(gens)), dtype=np.int64)
        # enumerate U_1 elements as products of generator powers
        cur = {tuple([0] * len(gens)): np.eye(1, k, 0, dtype=np.int64)[0]}
        for gi, i in enumerate(gens):
            gen = np.zeros(k, dtype=np.int64); gen[0] = 1; gen[i] = (gen[i] + 1) % q
            new = {}
            for key, val in cur.items():
                p_ = val.copy()
                for e in range(orders[gi]):
                    kk = list(key); kk[gi] = e
                    new[tuple(kk)] = p_
                    p_ = mul(p_, gen)
            cur = new
        assert len(cur) == q ** (k - 1), "U_1 enumeration not bijective"
        u1_index = {}
        for key, val in cur.items():
            u1_index[int((val * q ** np.arange(k)).sum())] = key
        assert len(u1_index) == q ** (k - 1), "generators do not generate U_1 freely"
        units = np.nonzero(rdig[:, 0] != 0)[0]
        inv0 = np.array([0] + [pow(c, q - 2, q) for c in range(1, q)])
        # h(a) = F(psi_a), b_j = a_{k-1-j} (j < k), 0 beyond
        H = np.zeros(shape, dtype=complex)
        Pc = np.zeros(shape); P0c = np.zeros(shape)
        bd = np.zeros((len(units), n), dtype=np.int64)
        bd[:, :k] = rdig[units][:, ::-1]
        bidx = (bd * pw).sum(-1)
        for pos, a in enumerate(units):
            a0 = rdig[a, 0]
            u1 = (rdig[a] * inv0[a0]) % q
            key = (dlog[a0],) + u1_index[int((u1 * q ** np.arange(k)).sum())]
            H[key] = Fv[bidx[pos]]; Pc[key] = P[bidx[pos]]; P0c[key] = P0[bidx[pos]]
        x = np.fft.fftn(H)                                        # x_chi = sum_a conj(chi)(a) h(a)
        ax2 = np.abs(x) ** 2
        s2 = float(ax2.sum()); s4 = float((ax2 ** 2).sum())
        gate = abs(s2 - Phi * Pc.sum()) / (Phi * Pc.sum())
        # chi(-1): -1 has e0 = (q-1)/2, U_1 part trivial -> chi_xi(-1) = (-1)^{xi_0}
        sign = np.ones(shape);
        if q > 2:
            xi0 = np.arange(q - 1).reshape((q - 1,) + (1,) * len(gens))
            sign = np.where((xi0 * ((q - 1) // 2)) % (q - 1) == 0, 1.0, -1.0) * np.ones(shape)
        s2m = float((sign * ax2).sum())
        realmask = np.zeros(shape, dtype=bool)
        for xi0_ in (0, (q - 1) // 2) if q > 2 else (0,):
            realmask[(xi0_,) + (0,) * len(gens)] = True
        s4r = float((ax2[realmask] ** 2).sum())
        tot4 = float((Pc ** 2).sum())
        null = (2 * s2 ** 2 + s2m ** 2 - 3 * s4 + s4r) / Phi ** 3
        pair = (2 * s2 ** 2 - s4) / Phi ** 3
        e2m = float(((Pc - P0c) ** 2).sum())
        conn = tot4 - null
        totc += conn; totE2 += e2m; totp += Pc.sum()
        pr(f"{v:2d} {k:2d} {Phi:6d}  {Pc.sum()/(N*I):10.5f}  {e2m/N/Z:+.5f}  | {tot4/N/Z:11.4f} {null/N/Z:11.4f} {conn/N/Z:+.6f}   {(tot4-pair)/N/Z:+.6f}  | Parseval {gate:.1e}")
    # the trivial character (a = 0) contributes P = I^2 exactly and no fluctuation
    pr(f"total over v: conn(conj) {totc/N/Z:+.6f}   E2meas {totE2/N/Z:+.5f} (all of sumE2/Z {E2_total/Z:+.5f} up to psi = 1)   sumP share {totp/(N*I) + I/N:.6f}")
    if outfile: open(outfile, "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else None)
