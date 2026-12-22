"""Second moments of the irreducibles' Fourier transform per conductor family against Hardy-Littlewood,
and the per-class decomposition of every first-order term of X33's residual (SECOND_22DEC.md).

Setting as in fourier4.py / ms_fixedq.py: X = indicator of monic irreducibles of degree n on V = F_q^n, N = q^n,
I = |X|, A = pair counts, b = I^2/N, S = pair singular series, AHL = b S (AHL(0) = I), E = A - AHL,
P = |F|^2 = FT(A), P0 = FT(AHL), Z = sum_{g != 0} b S (Poisson unit).

Exact identities used (all checked in the output):
  sum_psi (P - P0) = N E(0) + ... = sum_g E(g) = I(I-1) - Z                           (first moment)
  (2/N) sum_psi P0 (P - P0) = 2 sum_g AHL(g) E(g)                                     (own-pair term)
  lin_g = sum_g E(g) K(g),  K(g) = 2 hl_g / AHL(g), hl_g = fqr's hl(g)/(q-1)  =>  lin_g = (1/N) sum_psi FT(E) conj(FT(K))
  sum_{g != 0} E^2 = (1/N) sum_psi (P - P0)^2
so every first-order (in E) term of rho = sum E^2 + cross - lin_g - lin_diag - D has an exact per-class split.

Per modulus m (monic, deg d): the characters psi_a, a coprime to m, deg a < d, b_k = [a t^k mod m]_{d-1};
sum_a P(psi_a), sum_a P0(psi_a), and the leading Ramanujan value b N tail2 / phi(m)^2 for squarefree m (0 otherwise).

Run: python3 s2_family.py q n [rowsfile] [outfile] [dmax]      (full)
     python3 s2_family.py q n fano                               (sum E^2 / Z only, for the Fano slope)"""
import sys, itertools, numpy as np

def main(q, n, rowsfile=None, outfile=None, dmax=None, fano_only=False):
    N = q ** n
    pw = q ** np.arange(n)
    idx = np.arange(N)
    dig = (idx[:, None] // pw[None, :]) % q
    def to_idx(dg):
        return (dg * pw[:dg.shape[-1]]).sum(-1)
    def mult_idx(Pd, d, L, monic):
        W = np.array(list(itertools.product(range(q), repeat=L - d)), dtype=np.int64).reshape(-1, L - d)
        if monic:
            W = np.concatenate([W, np.ones((len(W), 1), dtype=np.int64)], 1)
        prod = np.zeros((len(W), L + 1), dtype=np.int64)
        for k in range(d + 1):
            if Pd[k]: prod[:, k:k + W.shape[1]] += Pd[k] * W
        prod %= q
        return to_idx(prod[:, :L])
    irr = {}
    for d in range(1, n):
        comp = np.zeros(q ** d, dtype=np.int8)
        for e in range(1, d // 2 + 1):
            for Pp in irr[e]:
                comp[mult_idx(Pp, e, d, True)] = 1
        irr[d] = [[(j // q ** k) % q for k in range(d)] + [1] for j in np.nonzero(comp == 0)[0]]
    comp = np.zeros(N, dtype=np.int8)
    for d in range(1, n // 2 + 1):
        for Pp in irr[d]:
            comp[mult_idx(Pp, d, n, True)] = 1
    X = (comp == 0).astype(np.float64); I = int(X.sum()); del comp
    F = np.fft.fftn(X.reshape((q,) * n)).ravel()
    P = F.real ** 2 + F.imag ** 2
    A = np.rint(np.fft.ifftn(P.reshape((q,) * n)).ravel().real)
    del F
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
            S[mult_idx(Pp, d, n, False)] *= f_div / f_not
    tail2 = 1.0
    for d in range(n, 120):
        tail2 *= (1 - 1 / (float(q) ** d - 1) ** 2) ** pi_q(d)
    S *= tail2; S0 = S[0]; S[0] = 0
    b = I * I / N
    AHL = b * S; AHL[0] = I
    Z = AHL[1:].sum()
    E = A - AHL
    P0 = np.fft.fftn(AHL.reshape((q,) * n)).ravel().real
    Pz = P - P0
    E2 = float((E[1:] ** 2).sum())
    out = []
    def pr(s):
        print(s, flush=True); out.append(s)
    pr(f"q {q} n {n} N {N} I {I} Z {Z:.3f} b {b:.6f} tail2 {tail2:.9f} sumE2/Z {E2/Z:+.5f} 2sumbSE/Z {2*float((AHL[1:]*E[1:]).sum())/Z:+.5f} "
       f"[I(I-1)-Z]/N {(I*(I-1)-Z)/N:+.5f} check sum(P-P0)/N {Pz.sum()/N:+.5f}")
    if fano_only:
        if outfile: open(outfile, "w").write("\n".join(out) + "\n")
        return
    # ---- kernel of lin_g from fqr's rows
    K = np.zeros(N); have_rows = False
    if rowsfile:
        R = np.loadtxt(rowsfile)
        g = R[:, 0].astype(np.int64); hl = R[:, 5]
        assert np.allclose(R[:, 3], A[g]) and np.allclose(R[:, 2], S[g], rtol=1e-6)
        for c in range(1, q):
            cg = to_idx((dig[g] * c) % q); K[cg] = 2 * (hl / (q - 1)) / AHL[cg]
        have_rows = True
        lin_g_direct = float((E * K).sum())
        Kt = np.fft.fftn(K.reshape((q,) * n)).ravel()
        Et = np.fft.fftn(E.reshape((q,) * n)).ravel()
        lin_g_fourier = float((Et * np.conj(Kt)).sum().real) / N
        pr(f"lin_g direct {lin_g_direct:.3f} fourier {lin_g_fourier:.3f}  lin_g/Z {lin_g_direct/Z:+.5f}  cross/Z {(2*float((AHL[1:]*E[1:]).sum()) - lin_g_direct)/Z:+.5f}")
    # ---- conductor degree of every psi (Berlekamp-Massey)
    inv = [0] + [pow(a, q - 2, q) for a in range(1, q)]
    def lincomp(seq):
        C = [1]; B = [1]; L = 0; m = 1; bb = 1
        for i, s_i in enumerate(seq):
            dlt = s_i
            for k in range(1, L + 1):
                dlt = (dlt + C[k] * seq[i - k]) % q
            if dlt == 0:
                m += 1; continue
            T = C[:]
            coef = (dlt * inv[bb]) % q
            if len(C) < len(B) + m: C += [0] * (len(B) + m - len(C))
            for k in range(len(B)):
                C[k + m] = (C[k + m] - coef * B[k]) % q
            if 2 * L <= i:
                L = i + 1 - L; B = T; bb = dlt; m = 1
            else:
                m += 1
        return L
    cond = np.array([lincomp(row) for row in dig.tolist()], dtype=np.int16); cond[0] = 0
    pr("per conductor degree d, Poisson units (/Z): first moment sum(P-P0)/N; own-pair 2 sum P0(P-P0)/N; lin_g part; cross part; sumE2 part; "
       "mean power ratio sumP/sumP0")
    pr("  d   #psi   first/Z     ownpair/Z   lin_g/Z     cross/Z     sumE2/Z    sumP/sumP0")
    tot = np.zeros(5)
    for d in sorted(set(cond.tolist())):
        sel = cond == d
        first = Pz[sel].sum() / N
        own = 2 * (P0[sel] * Pz[sel]).sum() / N
        lg = float((Et[sel] * np.conj(Kt[sel])).sum().real) / N if have_rows else float('nan')
        e2 = (Pz[sel] ** 2).sum() / N
        ratio = P[sel].sum() / P0[sel].sum() if P0[sel].sum() != 0 else float('nan')
        tot += np.array([first, own, lg if have_rows else 0, own - lg if have_rows else 0, e2])
        pr(f"{d:3d} {int(sel.sum()):7d} {first/Z:+.6f} {own/Z:+.6f} {lg/Z:+.6f} {(own-lg)/Z:+.6f} {e2/Z:+.6f} {ratio:10.6f}")
    pr(f"sum        {tot[0]/Z:+.6f} {tot[1]/Z:+.6f} {tot[2]/Z:+.6f} {tot[3]/Z:+.6f} {tot[4]/Z:+.6f}")
    # ---- per modulus: sum_a P, sum_a P0, leading Ramanujan value
    dmax = (n + 1) // 2 + 1 if dmax is None else dmax
    # polynomial helpers (coefficient lists low -> high, monic)
    def polymod(a, m):
        a = list(a); dm = len(m) - 1
        for i in range(len(a) - 1, dm - 1, -1):
            c = a[i]
            if c:
                for j in range(dm + 1):
                    a[i - dm + j] = (a[i - dm + j] - c * m[j]) % q
        return a[:dm]
    def factor_type(m):
        d = len(m) - 1; rem = list(m); pat = []
        for e in range(1, d + 1):
            if e > (len(rem) - 1): break
            for Pp in irr.get(e, []):
                if len(rem) - 1 < e: break
                k = 0
                while len(rem) - 1 >= e and not any(polymod(rem, Pp)):
                    # divide rem by Pp
                    quo = [0] * (len(rem) - e); r = list(rem)
                    for i in range(len(rem) - 1, e - 1, -1):
                        c = r[i]; quo[i - e] = c
                        for j in range(e + 1): r[i - e + j] = (r[i - e + j] - c * Pp[j]) % q
                    rem = quo; k += 1
                if k: pat.append((e, k))
        if len(rem) - 1 > 0: pat.append((len(rem) - 1, 1))
        return tuple(sorted(pat))
    pr("per family type (deg d; type = (prime degree, exponent) pattern): #moduli, Phi(m), mean power per character p = sum_a P / Phi,"
       " HL p0 = sum_a P0 / Phi, leading Ramanujan pR = b N tail2 / phi(m)^2 [squarefree], p/p0 - 1, p/pR, sumE2 share of the type (/Z)")
    pr("  d  type                 #m   Phi      p/(bN)        p0/(bN)       pR/(bN)       p/p0-1      p/pR     sumE2/Z    first/Z")
    fam = {}
    for d in range(1, dmax + 1):
        Rn = q ** d
        rdig = (np.arange(Rn)[:, None] // (q ** np.arange(d))[None, :]) % q
        for low in itertools.product(range(q), repeat=d):
            m = list(low) + [1]
            tk = np.zeros((n, d), dtype=np.int64)
            cur = np.zeros(d, dtype=np.int64); cur[0] = 1
            for k in range(n):
                tk[k] = cur
                top = cur[d - 1]; nxt = np.roll(cur, 1); nxt[0] = 0
                cur = (nxt - top * np.array(m[:d])) % q
            # units a (deg < d, coprime to m): coprime iff gcd = 1; test via the residue multiplication? cheaper: a is a unit iff
            # the map x -> a x mod m is injective; use polynomial gcd by trial: a coprime to m iff no irreducible factor of m divides a
            typ = factor_type(m)
            # irreducible factors of m for the coprimality test
            facs = []
            for (e, k) in typ:
                for Pp in irr.get(e, []):
                    if not any(polymod(m, Pp)): facs.append(Pp)
            def divides(Pp, a):
                a = list(a)
                while a and a[-1] == 0: a.pop()
                if not a: return True
                if len(a) < len(Pp): return False
                return not any(polymod(a, Pp))
            units = [aidx for aidx in range(1, Rn) if not any(divides(Pp, rdig[aidx].tolist()) for Pp in facs)]
            # characters psi_a: b_k = [a t^k mod m]_{d-1}; a t^k mod m = sum_j a_j (t^{j+k} mod m)
            # t^{j+k} mod m for j + k <= 2d - 2 + ... need k < n, j < d: compute t^s mod m for s < n + d
            ts = np.zeros((n + d, d), dtype=np.int64)
            cur = np.zeros(d, dtype=np.int64); cur[0] = 1
            for s_ in range(n + d):
                ts[s_] = cur
                top = cur[d - 1]; nxt = np.roll(cur, 1); nxt[0] = 0
                cur = (nxt - top * np.array(m[:d])) % q
            U = len(units)
            av = rdig[units]                                   # U x d coefficients of a
            # [a t^k mod m]_{d-1} = sum_j a_j ts[j+k][d-1]
            topc = ts[:, d - 1]                                # length n + d
            bk = np.zeros((U, n), dtype=np.int64)
            for j in range(d):
                bk += av[:, j:j + 1] * topc[j:j + n][None, :]
            bk %= q
            bidx = (bk * pw).sum(-1)
            phim = U
            sP = P[bidx].sum(); sP0 = P0[bidx].sum(); sE2 = (Pz[bidx] ** 2).sum()
            sqf = all(k == 1 for (_, k) in typ)
            pR = b * N * tail2 / phim ** 2 if sqf else 0.0
            key = (d, typ)
            f = fam.setdefault(key, dict(nm=0, Phi=phim, sP=0.0, sP0=0.0, sE2=0.0, pRs=0.0, condok=0))
            f['nm'] += 1; f['sP'] += sP; f['sP0'] += sP0; f['sE2'] += sE2; f['pRs'] += pR * phim
            f['condok'] += int((cond[bidx] == d).all())
    for (d, typ), f in sorted(fam.items()):
        p = f['sP'] / (f['nm'] * f['Phi']); p0 = f['sP0'] / (f['nm'] * f['Phi']); pR = f['pRs'] / (f['nm'] * f['Phi'])
        tname = "".join(f"({e}{'^'+str(k) if k > 1 else ''})" for e, k in typ)
        pr(f"{d:3d}  {tname:18s} {f['nm']:4d} {f['Phi']:5d}  {p/(b*N):12.4e}  {p0/(b*N):12.4e}  {pR/(b*N):12.4e}  {p/p0-1:+.5f}  "
           f"{(p/pR if pR else float('nan')):8.4f}  {f['sE2']/N/Z:+.6f} {(f['sP']-f['sP0'])/N/Z:+.7f}  cond_ok {f['condok']}/{f['nm']}")
    if outfile: open(outfile, "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    q, n = int(sys.argv[1]), int(sys.argv[2])
    if len(sys.argv) > 3 and sys.argv[3] == "fano":
        main(q, n, fano_only=True, outfile=sys.argv[4] if len(sys.argv) > 4 else None)
    else:
        main(q, n, sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "-" else None,
             sys.argv[4] if len(sys.argv) > 4 else None, int(sys.argv[5]) if len(sys.argv) > 5 else None)
