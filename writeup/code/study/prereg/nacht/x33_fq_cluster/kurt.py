"""Per-family kurtosis of the character sums pi_n(chi) in F_q[t] (KURTOSIS_22DEC.md).

For every monic modulus m of degree d <= dmax and every primitive character chi mod m:
   Y_chi = sum_j alpha_j^n = -(n pi_n(chi) + PP_chi),  PP_chi = sum_{e | n, e < n} e sum_{deg P = e} chi(P)^{n/e}
(the Lambda identity, checked per character).  Family moments over the primitive characters, split by parity
(chi even = trivial on F_q^*) which fixes the number of nontrivial zeros g = d - 1 - [even]:
   M2 = mean |Y|^2, M4 = mean |Y|^4, kappa = M4 / M2^2;  Rains (Haar unitary, n >= g): M2 = g q^n, M4 = (2g^2 - g) q^{2n},
   kappa = 2 - 1/g.   Same for Z_chi = n pi_n(chi) (zeros plus prime powers).
Contribution of the kurtosis to the pair-count variance (MS_22DEC.md: diag_m = (s2^2 - s4)/U^3 + offsets, x_chi = G pi_n):
   excess_m = (s4_ref - s4)/U^3 with s4_ref = sum_chi |G_chi|^4 kappa_ref |pi|^2-mean^2 of chi's (parity) subfamily,
in Poisson units /(N Z); summed over d.  Run: python3 kurt.py q n [dmax] [outfile]"""
import sys, itertools, numpy as np

def polymod(a, m, q):
    a = list(a); dm = len(m) - 1
    for i in range(len(a) - 1, dm - 1, -1):
        c = a[i]
        if c:
            for j in range(dm + 1): a[i - dm + j] = (a[i - dm + j] - c * m[j]) % q
    return a[:dm]

def polydiv(a, m, q):
    """a / m for monic m dividing a exactly; returns quotient coefficients."""
    a = list(a); dm = len(m) - 1; qt = [0] * (len(a) - dm)
    for i in range(len(a) - 1, dm - 1, -1):
        c = a[i]
        if c:
            qt[i - dm] = c
            for j in range(dm + 1): a[i - dm + j] = (a[i - dm + j] - c * m[j]) % q
    assert not any(a[:dm]); return qt

def main(q, n, dmax=None, outfile=None):
    dmax = (n + 1) // 2 if dmax is None else dmax
    N = q ** n; pw = q ** np.arange(n)
    idx = np.arange(N); dig = (idx[:, None] // pw[None, :]) % q
    def to_idx(dg): return (dg * pw[:dg.shape[-1]]).sum(-1)
    def mult_mark(Pd, d, L, arr, val, monic=False):
        W = np.array(list(itertools.product(range(q), repeat=L - d)), dtype=np.int64).reshape(-1, L - d)
        if monic: W = np.concatenate([W, np.ones((len(W), 1), dtype=np.int64)], 1)
        prod = np.zeros((len(W), L + 1), dtype=np.int64)
        for k in range(d + 1):
            if Pd[k]: prod[:, k:k + W.shape[1]] += Pd[k] * W
        prod %= q; ii = to_idx(prod[:, :L])
        if val is None: arr[ii] = 1
        else: return ii
    irr = {}
    for d in range(1, n):
        comp = np.zeros(q ** d, dtype=np.int8)
        for e in range(1, d // 2 + 1):
            for Pp in irr[e]: mult_mark(Pp, e, d, comp, None, monic=True)
        irr[d] = [[(j // q ** k) % q for k in range(d)] + [1] for j in np.nonzero(comp == 0)[0]]
    comp = np.zeros(N, dtype=np.int8)
    for d in range(1, n // 2 + 1):
        for Pp in irr[d]: mult_mark(Pp, d, n, comp, None, monic=True)
    X = (comp == 0).astype(np.float64); I = int(X.sum()); irr_idx = np.nonzero(comp == 0)[0]
    # Poisson unit Z = sum_{g != 0} b S(g)
    def pi_q(d):
        s = 0
        for e in range(1, d + 1):
            if d % e: continue
            x = d // e; mu = 1; p = 2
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
            ii = mult_mark(Pp, d, n, S, 'idx'); S[ii] *= f_div / f_not
    tail2 = 1.0
    for d in range(n, 120): tail2 *= (1 - 1 / (float(q) ** d - 1) ** 2) ** pi_q(d)
    S *= tail2; S[0] = 0; b = I * I / N; Z = b * S[1:].sum()
    w = np.exp(2j * np.pi / q)
    out = []
    def pr(s): print(s, flush=True); out.append(s)
    pr(f"q {q} n {n} N {N} I {I} Z {Z:.3f} q^n {q**n}")
    pr("family rows: d type parity #prim g | M2/(g q^n) M4/M2^2 [Y: zeros only] | M2/(g q^n) M4/M2^2 [Z = n pi_n] | kappa_Rains = 2 - 1/g")
    fam = {}      # (d, type, parity) -> lists
    contrib = {}  # d -> [excess vs Rains, excess vs Gaussian 2, diag total] in Poisson units
    for d in range(1, dmax + 1):
        Rn = q ** d
        rdig = (np.arange(Rn)[:, None] // (q ** np.arange(d))[None, :]) % q
        c_r = c_g = c_diag = 0.0; nprim_d = 0; lam_ok = lam_bad = 0
        for low in itertools.product(range(q), repeat=d):
            m = list(low) + [1]
            # factorisation type of m
            fac = []; rest = m
            for e in range(1, d + 1):
                for Pp in irr[e]:
                    k = 0
                    while len(rest) - 1 >= e and not any(polymod(rest, Pp, q)):
                        rest = polydiv(rest, Pp, q); k += 1
                    if k: fac.append((e, k, Pp))
            typ = "".join(f"{e}^{k}," if k > 1 else f"{e}," for e, k, _ in sorted(fac, key=lambda t: (t[0], t[1])))[:-1]
            tk = np.zeros((n + 1, d), dtype=np.int64); cur = np.zeros(d, dtype=np.int64); cur[0] = 1
            for k in range(n + 1):
                tk[k] = cur; top = cur[d - 1]; nxt = np.roll(cur, 1); nxt[0] = 0
                cur = (nxt - top * np.array(m[:d])) % q
            def reduce_rows(D):
                L = D.shape[-1]; r = (D @ tk[:L]) % q
                return (r * (q ** np.arange(d))).sum(-1)
            tk2 = np.zeros((2 * d - 1, d), dtype=np.int64); cur = np.zeros(d, dtype=np.int64); cur[0] = 1
            for k in range(2 * d - 1):
                tk2[k] = cur; top = cur[d - 1]; nxt = np.roll(cur, 1); nxt[0] = 0
                cur = (nxt - top * np.array(m[:d])) % q
            conv = np.zeros((Rn, Rn, 2 * d - 1), dtype=np.int64)
            for i in range(d):
                for j in range(d): conv[:, :, i + j] += rdig[:, None, i] * rdig[None, :, j]
            conv %= q
            mul = ((conv @ tk2) % q * (q ** np.arange(d))).sum(-1)
            units = [x for x in range(Rn) if (mul[x] == 1).any()]
            U = len(units); upos = {x: i for i, x in enumerate(units)}
            umul = np.array([[upos[mul[x, y]] for y in units] for x in units])
            rng = np.random.default_rng(1)
            M = np.zeros((U, U), dtype=complex); coef = rng.normal(size=U) + 1j * rng.normal(size=U)
            for gi in range(U): M[umul[gi], np.arange(U)] += coef[gi]
            vals, vecs = np.linalg.eig(M)
            chars = vecs.T / vecs.T[:, upos[1]][:, None]
            assert np.allclose(np.abs(chars), 1, atol=1e-8)
            sub = np.arange(U) if U <= 120 else np.random.default_rng(2).choice(U, 120, replace=False)
            assert np.allclose(chars[:, umul[sub[:, None], sub[None, :]]], chars[:, sub, None] * chars[:, None, sub], atol=1e-7)
            # primitivity: nontrivial on {x = 1 mod m/P} for every prime P | m
            prim = np.ones(U, dtype=bool)
            for e, k, Pp in fac:
                mp = polydiv(m, Pp, q)                       # m / P
                if len(mp) == 1:                             # m = P: all nonprincipal characters primitive
                    prim &= ~np.all(np.abs(chars - 1) < 1e-8, axis=1)
                    continue
                H = [upos[x] for x in units if polymod(list(rdig[x]) , mp, q) == [1] + [0] * (len(mp) - 2)]
                prim &= ~np.all(np.abs(chars[:, H] - 1) < 1e-8, axis=1)
            # parity: even iff trivial on the constants
            consts = [upos[c] for c in range(1, q)]
            even = np.all(np.abs(chars[:, consts] - 1) < 1e-8, axis=1)
            # pi_n(chi), prime-power term, Y
            Dn = np.concatenate([dig[irr_idx], np.ones((len(irr_idx), 1), dtype=np.int64)], 1)
            cnt = np.bincount(reduce_rows(Dn), minlength=Rn)
            pin = chars @ np.array([cnt[x] for x in units], dtype=float)
            PP = np.zeros(U, dtype=complex)
            for e in range(1, n):
                if n % e: continue
                for Pp in irr[e]:
                    Pres = reduce_rows(np.array([Pp]))[0]
                    if Pres not in upos: continue
                    r = Pres
                    for _ in range(n // e - 1): r = mul[r, Pres]
                    PP += e * chars[:, upos[r]]
            Zc = n * pin; Y = -(Zc + PP)
            # Lambda identity check on a sample of primitive characters (zeros of L)
            if d <= n // 2:
                for ci in np.nonzero(prim)[0][:3]:
                    coeffs = []
                    for k in range(d):
                        fk = np.array(list(itertools.product(range(q), repeat=k)), dtype=np.int64).reshape(q ** k, k)
                        fk = np.concatenate([fk, np.ones((len(fk), 1), dtype=np.int64)], 1)
                        rr = reduce_rows(fk); coeffs.append(sum(chars[ci, upos[x]] for x in rr if x in upos))
                    c = np.array(coeffs, dtype=complex)
                    while len(c) > 1 and abs(c[-1]) < 1e-9: c = c[:-1]
                    al = np.roots(c) if len(c) > 1 else np.array([])
                    gz = int(np.sum(np.abs(np.abs(al) ** 2 - q) < 1e-6))
                    ok = abs(Y[ci] - (al ** n).sum()) < 1e-6 * max(1, abs(Y[ci])) and gz == d - 1 - int(even[ci])
                    lam_ok += ok; lam_bad += (not ok)
            top = np.array([rdig[x, d - 1] for x in units]); G = np.conj(chars) @ (w ** top)
            x_chi = G * pin
            s2 = float((np.abs(x_chi) ** 2).sum()); s4 = float((np.abs(x_chi) ** 4).sum())
            # references for s4: per character, kappa_ref * (subfamily mean |pi|^2)^2 * |G|^4
            princ = np.all(np.abs(chars - 1) < 1e-8, axis=1)
            s4_r = s4_g = float((np.abs(x_chi[princ]) ** 4).sum())      # the principal character is deterministic: same in both
            for par in (False, True):
                for pr_ in (False, True):
                    sel = (even == par) & (prim == pr_)
                    if not sel.any(): continue
                    princ = np.all(np.abs(chars - 1) < 1e-8, axis=1)
                    sel &= ~princ
                    if not sel.any(): continue
                    m2 = float((np.abs(pin[sel]) ** 2).mean())
                    g = d - 1 - int(par)
                    kr = (2 - 1 / g) if (pr_ and g >= 1) else 2.0
                    s4_r += float((np.abs(G[sel]) ** 4).sum()) * kr * m2 ** 2
                    s4_g += float((np.abs(G[sel]) ** 4).sum()) * 2.0 * m2 ** 2
            c_r += (s4_r - s4) / U ** 3; c_g += (s4_g - s4) / U ** 3; c_diag += (s2 ** 2 - s4) / U ** 3
            for par in (False, True):
                sel = prim & (even == par)
                if not sel.any(): continue
                key = (d, typ, "even" if par else "odd")
                f = fam.setdefault(key, {"Y2": [], "Y4": [], "Z2": [], "Z4": [], "n": 0})
                f["Y2"] += list(np.abs(Y[sel]) ** 2); f["Y4"] += list(np.abs(Y[sel]) ** 4)
                f["Z2"] += list(np.abs(Zc[sel]) ** 2); f["Z4"] += list(np.abs(Zc[sel]) ** 4); f["n"] += int(sel.sum())
                nprim_d += int(sel.sum())
        mult = q ** max(0, 2 * d - n - 1)
        contrib[d] = (c_r / N / Z / mult, c_g / N / Z / mult, c_diag / N / Z / mult)
        pr(f"d {d}: primitive {nprim_d}, Lambda/zero-count checks {lam_ok} ok {lam_bad} bad; kurtosis excess (Poisson units, /mult {mult}): vs Rains {contrib[d][0]:+.5f}  vs Gaussian {contrib[d][1]:+.5f}  diag total {contrib[d][2]:+.5f}")
    for key in sorted(fam):
        d, typ, par = key; f = fam[key]; g = d - 1 - (par == "even")
        if g < 1: continue
        Y2 = np.mean(f["Y2"]); Y4 = np.mean(f["Y4"]); Z2 = np.mean(f["Z2"]); Z4 = np.mean(f["Z4"])
        pr(f"  {d} {typ:9s} {par:4s} {f['n']:6d} g={g} | {Y2/(g*q**n):7.4f} {Y4/Y2**2:7.4f} | {Z2/(g*q**n):7.4f} {Z4/Z2**2:7.4f} | {2-1/g:.4f}")
    tr = sum(v[0] for v in contrib.values()); tg = sum(v[1] for v in contrib.values()); td = sum(v[2] for v in contrib.values())
    pr(f"sum d <= {dmax}: excess vs Rains {tr:+.5f}, vs Gaussian {tg:+.5f}, diag {td:+.5f}   (Poisson units)")
    if outfile: open(outfile, "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), int(a[2]), int(a[3]) if len(a) > 3 and a[3] != '-' else None, a[4] if len(a) > 4 else None)
