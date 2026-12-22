"""Fixed-q character formula for the pair-count variance in F_q[t], evaluated exactly (MS_22DEC.md).

Setting (fqr.c / fourier4.py): X = indicator of monic irreducibles of degree n on V = F_q^n, N = q^n, I = |X|,
A(g) = #{u : u, u+g irr}, additive characters psi, F(psi) = sum_u X(u) psi(u), P = |F|^2 = FT(A),
P0 = FT(b S) with b = I^2/N and S the pair singular series; sum_g E(g)^2 = (1/N) sum_psi (P - P0)^2.

Characters of conductor m (monic, deg m = d, 2d <= n): psi_a(g) = e_q([a g mod m]_{d-1}), a coprime to m, deg a < d.
For every such a,  F(psi_a) = (1/Phi) sum_{chi mod m} chi(a) G(chi) pi_n(chi),
   pi_n(chi) = sum_{u irr, deg n} chi(u),   G(chi) = sum_{x mod m, coprime} conj(chi)(x) e_q(x_{d-1})      [exact]
Hence with x_chi = G(chi) pi_n(chi):
   sum_a P(psi_a)   = (1/Phi)   sum_chi |x_chi|^2                                                     [exact]
   sum_a P(psi_a)^2 = (1/Phi^3) sum_{chi1 chi2 = chi3 chi4} x1 x2 conj(x3 x4)                          [exact]
The diagonal pairs (chi1 = chi3, chi2 = chi4 or chi1 = chi4, chi2 = chi3) give the independent-phase value
   DIAG_m = (1/Phi^3) [ 2 (sum |x|^2)^2 - sum |x|^4 ];   CONN_m = sum_a P^2 - DIAG_m  is the connected four-character term.
Zeros: for chi != chi_0, L(u, chi) = sum_{k < d} (sum_{deg f = k, monic} chi(f)) u^k, and
   sum_{deg f = n} Lambda(f) chi(f) = - sum_j alpha_j^n  (inverse zeros alpha_j; |alpha_j| = sqrt q or 1)         [checked]
   so pi_n(chi) = -(1/n) [ sum_j alpha_j^n + sum_{e | n, e < n} e sum_{deg P = e} chi(P)^{n/e} ].

Run: python3 ms_fixedq.py q n [outfile]
"""
import sys, itertools, numpy as np

def main(q, n, outfile=None, dmax=None):
    dmax = n // 2 if dmax is None else dmax
    N = q ** n
    pw = q ** np.arange(n)
    idx = np.arange(N)
    dig = (idx[:, None] // pw[None, :]) % q
    def to_idx(dg):
        return (dg * pw[:dg.shape[-1]]).sum(-1)
    def mult_mark(Pd, d, L, arr, val, monic=False):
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
        else: return ii
    # irreducibles of every degree < n (digit lists, leading 1 appended)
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
    irr_idx = np.nonzero(comp == 0)[0]
    F = np.fft.fftn(X.reshape((q,) * n)).ravel()
    P = F.real ** 2 + F.imag ** 2
    # singular series S and P0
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
    Z = AHL[1:].sum()                                  # Poisson unit: sum_{g != 0} b S(g)
    P0 = np.fft.fftn(AHL.reshape((q,) * n)).ravel().real
    A = np.rint(np.fft.ifftn(P.reshape((q,) * n)).ravel().real)
    E2_total = float(((A - AHL)[1:] ** 2).sum())
    w = np.exp(2j * np.pi / q)
    out = []
    def pr(s):
        print(s); out.append(s)
    pr(f"q {q} n {n} N {N} I {I} Z {Z:.3f} sumE2/Z {E2_total / Z:+.5f}   (1/N)sumP^2/Z {float((P**2).sum())/N/Z:.4f}")
    pr("per conductor class d (2d <= n), Poisson units: meas = (1/N)sum_a (P-P0)^2 / Z over the class; "
       "diag = independent-phase value with the exact |x_chi|; conn = meas - diag; also (1/N)sum P^2 and its diagonal split")
    pr(" d  #m   #a   #psi  mult  sumP/(NI)   meas(E2)    diag(E2)    conn(E2)   | fourth: total     diag      conn      null(conj)  conn(conj) | RH ok  Lam ok  F ok")
    tot = {}
    for d in range(1, dmax + 1):
        # residue arithmetic mod m: residues as digit tuples of length d <-> index
        Rn = q ** d
        rdig = (np.arange(Rn)[:, None] // (q ** np.arange(d))[None, :]) % q
        acc = dict(meas=0.0, diag=0.0, conn=0.0, f_tot=0.0, f_diag=0.0, f_conn=0.0, f_null=0.0, f_connc=0.0, sP=0.0, na=0, rh=0, rhbad=0, lam=0, lambad=0, fbad=0)
        monics = list(itertools.product(range(q), repeat=d))
        for low in monics:
            m = list(low) + [1]
            # t^k mod m for k < n + 1 (for reducing degree-n polynomials), as digit rows
            tk = np.zeros((n + 1, d), dtype=np.int64)
            cur = np.zeros(d, dtype=np.int64); cur[0] = 1
            for k in range(n + 1):
                tk[k] = cur
                # multiply by t
                top = cur[d - 1]
                nxt = np.roll(cur, 1); nxt[0] = 0
                nxt = (nxt - top * np.array(m[:d])) % q
                cur = nxt
            def reduce_rows(D):          # D: (..., L) digits (L <= n+1) -> residue index
                L = D.shape[-1]
                r = (D @ tk[:L]) % q
                return (r * (q ** np.arange(d))).sum(-1)
            # multiplication table of residues
            tk2 = np.zeros((2 * d - 1, d), dtype=np.int64)
            cur = np.zeros(d, dtype=np.int64); cur[0] = 1
            for k in range(2 * d - 1):
                tk2[k] = cur
                top = cur[d - 1]; nxt = np.roll(cur, 1); nxt[0] = 0
                cur = (nxt - top * np.array(m[:d])) % q
            # product digits of x*y (length 2d-1) via convolution
            conv = np.zeros((Rn, Rn, 2 * d - 1), dtype=np.int64)
            for i in range(d):
                for j in range(d):
                    conv[:, :, i + j] += rdig[:, None, i] * rdig[None, :, j]
            conv %= q
            mul = ((conv @ tk2) % q * (q ** np.arange(d))).sum(-1)      # Rn x Rn table of residue indices
            one = 1  # index of residue 1
            units = [x for x in range(Rn) if (mul[x] == one).any()]
            U = len(units); upos = {x: i for i, x in enumerate(units)}
            umul = np.array([[upos[mul[x, y]] for y in units] for x in units])
            # characters: eigenvectors of a random combination of the regular representation
            rng = np.random.default_rng(1)
            M = np.zeros((U, U), dtype=complex)
            coef = rng.normal(size=U) + 1j * rng.normal(size=U)
            for gi in range(U):
                M[umul[gi], np.arange(U)] += coef[gi]          # (Perm(g) v)[g x] = v[x]
            vals, vecs = np.linalg.eig(M)
            chars = vecs.T / vecs.T[:, upos[one]][:, None]
            # gate: multiplicative, unimodular
            ok = np.allclose(np.abs(chars), 1, atol=1e-8)
            sub = np.arange(U) if U <= 120 else np.random.default_rng(2).choice(U, 120, replace=False)
            chk = chars[:, umul[sub[:, None], sub[None, :]]]                      # chi(xy) on a subset
            ok &= np.allclose(chk, chars[:, sub, None] * chars[:, None, sub], atol=1e-7)
            if not ok:
                pr(f"  character table failed for m = {m}"); continue
            # pi_n(chi): residues of the irreducibles of degree n
            Dn = np.concatenate([dig[irr_idx], np.ones((len(irr_idx), 1), dtype=np.int64)], 1)
            res = reduce_rows(Dn)
            cnt = np.bincount(res, minlength=Rn)
            cu = np.array([cnt[x] for x in units], dtype=float)
            pin = chars @ cu                                                # pi_n(chi)
            # Gauss sums G(chi) = sum_x conj(chi)(x) e_q(x_{d-1})
            top = np.array([rdig[x, d - 1] for x in units])
            G = np.conj(chars) @ (w ** top)
            x_chi = G * pin
            # F(psi_a) for all coprime a: (1/U) sum_chi chi(a) x_chi
            Fa = (chars.T @ x_chi) / U                                     # indexed by unit position of a
            # direct F(psi_a): b_k = [a t^k mod m]_{d-1}
            bk = np.array([[rdig[mul[a, reduce_rows(np.eye(1, n, k, dtype=np.int64))[0]], d - 1] for k in range(n)] for a in units])
            bidx = (bk * pw).sum(-1)
            Pa = P[bidx]
            if not np.allclose(np.abs(Fa) ** 2, Pa, rtol=1e-8, atol=1e-6): acc['fbad'] += 1
            P0a = P0[bidx]
            s2 = float((np.abs(x_chi) ** 2).sum()); s4 = float((np.abs(x_chi) ** 4).sum())
            pbar = s2 / U ** 2
            meas = float(((Pa - P0a) ** 2).sum())
            diag = U * pbar ** 2 - s4 / U ** 3 + float(((pbar - P0a) ** 2).sum())
            f_tot = float((Pa ** 2).sum()); f_diag = (2 * s2 ** 2 - s4) / U ** 3
            # conjugation-aware null: pairings plus the terms chi2 = conj(chi1), chi4 = conj(chi3)
            chim1 = chars[:, upos[q - 1]].real                         # chi(-1) = +-1
            s2m = float((chim1 * np.abs(x_chi) ** 2).sum())
            realc = np.abs(chars.imag).max(1) < 1e-8
            s4r = float((np.abs(x_chi[realc]) ** 4).sum())
            f_null = (2 * s2 ** 2 + s2m ** 2 - 3 * s4 + s4r) / U ** 3
            acc['meas'] += meas; acc['diag'] += diag; acc['conn'] += meas - diag
            acc['f_tot'] += f_tot; acc['f_diag'] += f_diag; acc['f_conn'] += f_tot - f_diag
            acc['f_null'] += f_null; acc['f_connc'] += f_tot - f_null
            acc['sP'] += float(Pa.sum()); acc['na'] += U
            acc.setdefault('cov', set()).update(bidx.tolist())
            if d > n // 2: continue        # zero checks only where the conductor is unique
            # zeros: L(u, chi) = sum_{k<d} (sum_{deg f = k} chi(f)) u^k ; check RH and the Lambda identity at degree n
            Lam_n = np.zeros(U, dtype=complex)
            # prime powers of degree n: P^(n/e), deg P = e | n
            for e in range(1, n):
                if n % e: continue
                for Pp in irr[e]:
                    Pres = reduce_rows(np.array([Pp]))[0]
                    if Pres not in upos: continue
                    r = Pres
                    for _ in range(n // e - 1): r = mul[r, Pres]
                    Lam_n += e * chars[:, upos[r]]
            Lam_n += n * pin
            for ci in range(U):
                if np.allclose(chars[ci], 1): continue              # principal character
                coeffs = []
                for k in range(d):
                    fk = np.array(list(itertools.product(range(q), repeat=k)), dtype=np.int64).reshape(q ** k, k)
                    fk = np.concatenate([fk, np.ones((len(fk), 1), dtype=np.int64)], 1)
                    rr = reduce_rows(fk)
                    coeffs.append(sum(chars[ci, upos[x]] for x in rr if x in upos))
                # L(u) = sum coeffs[k] u^k ; inverse zeros = roots of u^{deg} L(1/u)
                c = np.array(coeffs, dtype=complex)
                while len(c) > 1 and abs(c[-1]) < 1e-9: c = c[:-1]
                if len(c) == 1:
                    alphas = np.array([])
                else:
                    alphas = np.roots(c)
                mods = np.abs(alphas) ** 2
                if np.all(np.minimum(np.abs(mods - q), np.abs(mods - 1)) < 1e-6): acc['rh'] += 1
                else: acc['rhbad'] += 1
                if abs(Lam_n[ci] + (alphas ** n).sum()) < 1e-6 * max(1, abs(Lam_n[ci])): acc['lam'] += 1
                else: acc['lambad'] += 1
        tot[d] = acc
        acc['ncov'] = len(acc.get('cov', ()))
        pr(f"{d:2d} {len(monics):3d} {acc['na']:5d} {acc['ncov']:6d} {acc['na']/max(1,acc['ncov']):5.2f}  {acc['sP']/(N*I):9.5f}  {acc['meas']/N/Z:+.5f}  {acc['diag']/N/Z:+.5f}  {acc['conn']/N/Z:+.5f}   |"
           f" {acc['f_tot']/N/Z:9.4f} {acc['f_diag']/N/Z:9.4f} {acc['f_conn']/N/Z:+.5f} {acc['f_null']/N/Z:9.4f} {acc['f_connc']/N/Z:+.5f} | {acc['rh']}/{acc['rh']+acc['rhbad']} {acc['lam']}/{acc['lam']+acc['lambad']} {'ok' if acc['fbad']==0 else 'BAD'}")
    sm = sum(a['meas'] for a in tot.values()); sd = sum(a['diag'] for a in tot.values()); sc = sum(a['conn'] for a in tot.values())
    scc = sum(a['f_connc'] for a in tot.values())
    pr(f"sum over d <= {dmax}: meas {sm/N/Z:+.5f} diag {sd/N/Z:+.5f} conn {sc/N/Z:+.5f} conn(conj) {scc/N/Z:+.5f}  (classes d > n/2 carry the rest of sumE2/Z = {E2_total/Z:+.5f})")
    if outfile: open(outfile, "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else None, int(sys.argv[4]) if len(sys.argv) > 4 else None)
