"""The HL side of the pair-count variance in F_q[t] as numbers (FINITE_22DEC.md).

(a) Variance over shifts g of the HL pair prediction b S_2(g): exact by generating function, since
    S_2(g) = C_2 prod_{P | g} r(deg P), r(d) = (q^d - 1)/(q^d - 2), so
    sum_{deg g = k, monic} prod_{P|g} r_P = [u^k] (1 - q u)^{-1} prod_d (1 + (r(d) - 1) u^d)^{pi_q(d)}.
    This is the LEADING-order spread of the pair counts, O(b) in Poisson units, not the secondary term.
(b) The pure-HL secondary term of sum_g A(g)^2 by brute force over all pairs (g, g2):
    F_HL = [HL4 + I(I-1) + 2 T3_HL - sum_g b^2 S_2(g)^2] / Z,   HL4 = sum_{g != 0} sum_{g2 not in {0, +-g}} b4 S_4(g, g2),
    b = I^2/N, b4 = I^4/N^3, Z = sum_{g != 0} b S_2(g); compared with fqr.c's 'tail' at (3,5), (3,7), (5,5).
(c) Table of the bookkeeping H = lin_o + D - cross = sum E^2/Z + phi at every available point, and fits.

Run: python3 finite_hl.py  (about 2 minutes; the brute force is the (3,7) and (5,5) part)."""
import itertools, math, sys, time
import numpy as np

DMAX = 60

def pi_q(q, d):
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

def n_irr(q, n): return pi_q(q, n)

def C2(q):
    """prod over all primes of (1 - 2/|P|)/(1 - 1/|P|)^2 (log-summed)."""
    s = 0.0
    for d in range(1, DMAX + 1):
        P = float(q) ** d
        s += pi_q(q, d) * (math.log1p(-2 / P) - 2 * math.log1p(-1 / P))
    return math.exp(s)

def hl_pair_variance(q, n):
    """Returns Z, sum b^2 S^2, and the variance of bS over the N-1 nonzero shifts, in Poisson units (/Z)."""
    N = q ** n; I = n_irr(q, n); b = I * I / N; c = C2(q)
    def series(power):
        # coefficients of (1-qu)^{-1} prod_d (1 + (r(d)^power - 1) u^d)^{pi(d)} up to u^{n-1}
        coef = [0.0] * n
        coef[0] = 1.0
        for d in range(1, n):
            r = ((q ** d - 1) / (q ** d - 2)) ** power - 1
            for _ in range(pi_q(q, d)):
                for k in range(n - 1, d - 1, -1):
                    coef[k] += r * coef[k - d]
        # multiply by 1/(1 - q u)
        out = [0.0] * n
        acc = 0.0
        for k in range(n):
            acc = acc * q + coef[k]
            out[k] = acc
        return out
    s1 = series(1); s2 = series(2)
    sumS = (q - 1) * c * sum(s1[k] for k in range(n))          # over nonzero g of degree < n (units x monic)
    sumS2 = (q - 1) * c * c * sum(s2[k] for k in range(n))
    Z = b * sumS; sumb2S2 = b * b * sumS2
    var = sumb2S2 - Z * Z / (N - 1)
    return dict(N=N, I=I, b=b, Z=Z, sumS=sumS, sumrule=N - n - q / (q - 1), sumb2S2=sumb2S2, var_over_Z=var / Z, b_varS=b * (sumS2 / (N - 1) - (sumS / (N - 1)) ** 2) * c * c / (c * c))

# ---------- brute force S_4 over all pairs ----------
def polymulmod(a, b, q):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return r

def polymod(a, m, q):
    a = list(a); dm = len(m) - 1
    for i in range(len(a) - 1, dm - 1, -1):
        c = a[i]
        if c:
            for j in range(dm + 1): a[i - dm + j] = (a[i - dm + j] - c * m[j]) % q
    return a[:dm]

def irreducibles(q, dmax):
    irr = {0: []}
    for d in range(1, dmax + 1):
        lst = []
        for low in itertools.product(range(q), repeat=d):
            f = list(low) + [1]; ok = True
            for e in range(1, d // 2 + 1):
                for p in irr[e]:
                    if not any(polymod(f, p, q)): ok = False; break
                if not ok: break
            if ok: lst.append(f)
        irr[d] = lst
    return irr

def residues_mod(digits, p, q):
    """digits: (N, n) low->high coefficients of all polys of degree < n; returns an integer label of each residue mod p."""
    n = digits.shape[1]; d = len(p) - 1
    a = digits.astype(np.int64).copy()
    for i in range(n - 1, d - 1, -1):
        c = a[:, i].copy()
        for j in range(d + 1):
            a[:, i - d + j] = (a[:, i - d + j] - c * p[j]) % q
    lab = np.zeros(a.shape[0], dtype=np.int64)
    for j in range(d): lab += a[:, j] * q ** j
    return lab, a[:, :d]

def brute_F_HL(q, n):
    t0 = time.time()
    N = q ** n; I = n_irr(q, n); b = I * I / N; b4 = I ** 4 / N ** 3
    irr = irreducibles(q, n - 1)
    idx = np.arange(N)
    digits = np.array([(idx // q ** k) % q for k in range(n)]).T
    # log S_4 accumulator over nonzero (g, g2), and log S_2 over g
    L4 = np.zeros((N, N)); L2 = np.zeros(N)
    const4 = 0.0; const2 = 0.0
    for d in range(1, n):
        P = float(q) ** d
        with np.errstate(divide='ignore'):
            lf = np.log(np.maximum(1 - np.array([0.0, 1, 2, 3, 4]) / P, 0.0)) - 4 * math.log1p(-1 / P)   # -inf where nu >= |P|: S_4 = 0
        lf[0] = 0.0
        lf2 = np.array([0.0, math.log1p(-1 / P), math.log1p(-2 / P)]) - 2 * math.log1p(-1 / P)
        for p in irr[d]:
            lab, res = residues_mod(digits, p, q)
            z = (lab == 0)
            neglab = np.zeros(N, dtype=np.int64)
            for j in range(d): neglab += ((-res[:, j]) % q) * q ** j
            eq = lab[:, None] == lab[None, :]
            ng = lab[:, None] == neglab[None, :]
            z1 = z[:, None]; z2 = z[None, :]
            nu = 4 - 2 * z1 - 2 * z2 - eq - ng + 3 * (z1 & z2)
            L4 += lf[nu]
            L2 += np.where(z, lf2[1], lf2[2])
    # tails: primes of degree >= n: nu = 4 for nondegenerate pairs, 2 for pairs
    tail4 = 0.0; tail2 = 0.0
    for d in range(n, DMAX + 1):
        P = float(q) ** d; k = pi_q(q, d)
        tail4 += k * (math.log1p(-4 / P) - 4 * math.log1p(-1 / P))
        tail2 += k * (math.log1p(-2 / P) - 2 * math.log1p(-1 / P))
    S2 = np.exp(L2 + tail2); S2[0] = 0.0
    S4 = np.exp(L4 + tail4)
    # exclude degenerate columns: g = 0, g2 = 0, g2 = g, g2 = -g
    negidx = ((-digits) % q) @ np.array([q ** k for k in range(n)])
    mask = np.ones((N, N), dtype=bool)
    mask[0, :] = False; mask[:, 0] = False
    mask[idx, idx] = False; mask[idx, negidx] = False
    HL4 = b4 * S4[mask].sum()
    Z = b * S2.sum(); sumb2S2 = (b * S2) @ (b * S2)
    # 3-AP HL value: T3_HL = sum_{g != 0} b3 S_3({0, g, 2g}) with b3 = I^3/N^2 ; S_3 local: nu = #{0,g,2g} mod P
    b3 = I ** 3 / N ** 2
    L3 = np.zeros(N); tail3 = 0.0
    for d in range(1, n):
        P = float(q) ** d
        for p in irr[d]:
            lab, res = residues_mod(digits, p, q)
            z = (lab == 0)
            # 2g = 0 mod P iff g = 0 (q odd); {0,g,2g}: nu = 1 if z else 3 (q odd, P odd prime power: 2g != 0, 2g != g)
            L3 += np.where(z, math.log1p(-1 / P), (math.log1p(-3 / P) if P > 3 else -math.inf)) - 3 * math.log1p(-1 / P)
    for d in range(n, DMAX + 1):
        P = float(q) ** d; tail3 += pi_q(q, d) * (math.log1p(-3 / P) - 3 * math.log1p(-1 / P))
    S3 = np.exp(L3 + tail3); S3[0] = 0.0
    # 3-APs counted by fqr: T3 = #{(u, g): u, u+g, u+2g irreducible, g != 0}; (g and -g both counted) -> sum over nonzero g
    T3_HL = b3 * S3.sum()
    F = (HL4 + I * (I - 1) + 2 * T3_HL - sumb2S2) / Z
    return dict(N=N, I=I, Z=Z, sumb2S2=sumb2S2, HL4=HL4, T3_HL=T3_HL, F_HL=F, secs=time.time() - t0)

# ---------- the bookkeeping table (from f4_*.txt, s2_*_fano.txt, PHIQ/DEEPEN) ----------
# (q, n): sumE2/Z, cross, lin_o, 2dT3, tail(F_HL + pair-sum-rule part), phi ; H = lin_o + 2dT3 + tail - cross = sumE2 + phi
TABLE = {
    (3, 7):  dict(E2=0.14784, cross=0.00144, lin_o=0.14574, dT3=0.00794, tail=0.01821, phi=0.02262, twobSE=9651.245 / 96965.6722),
    (3, 9):  dict(E2=0.19631, cross=0.00014, lin_o=0.08873, dT3=0.00120, tail=0.13503, phi=0.02850, twobSE=283425.976 / 4767311.5277),
    (3, 11): dict(E2=0.23899, cross=0.00001, lin_o=0.05839, dT3=0.00047, tail=0.20551, phi=0.02537, twobSE=9640302.992 / 259320516.2926),
    (5, 5):  dict(E2=0.13730, cross=0.00120, lin_o=0.22476, dT3=-0.04188, tail=-0.00820, phi=0.03617, twobSE=50015.065 / 388597.2459),
    (5, 6):  dict(E2=0.26480, cross=0.00022, lin_o=0.16957, dT3=-0.03469, tail=0.10969, phi=-0.02046, twobSE=740432.503 / 6653311.4509),
    (5, 7):  dict(E2=0.23213, cross=0.00004, lin_o=0.11093, dT3=-0.02991, tail=0.16028, phi=0.00914, twobSE=7500089.646 / 124532448.0404),
}
# points with sum E^2/Z and phi only (s2_*_fano.txt; phi from PHIQ_22DEC / DEEPEN_21DEC)
PARTIAL = {(3, 5): dict(E2=0.03731, phi=0.023, twobSE=0.17920), (3, 13): dict(E2=0.27603, phi=0.027, twobSE=0.03295),
           (5, 9): dict(E2=0.27609, phi=None, twobSE=0.03753), (7, 5): dict(E2=0.23181, phi=0.0145 if False else None, twobSE=0.11070)}

def fit_line(xs, ys):
    xs = np.array(xs); ys = np.array(ys)
    A = np.vstack([xs, np.ones_like(xs)]).T
    (a, b), res, _, _ = np.linalg.lstsq(A, ys, rcond=None)
    pred = a * xs + b
    return a, b, float(np.max(np.abs(pred - ys)))

def main():
    print("(a) variance of the HL pair prediction over shifts (leading order), Poisson units")
    for q, n in [(3, 5), (3, 7), (3, 9), (3, 11), (3, 13), (5, 5), (5, 6), (5, 7), (5, 8), (5, 9)]:
        r = hl_pair_variance(q, n)
        print(f"  ({q},{n}): sum S = {r['sumS']:.4f} vs sum rule {r['sumrule']:.4f} (diff {r['sumS']-r['sumrule']:+.1e});"
              f" Var_g(bS)/Z = {r['var_over_Z']:.3f}   [b = {r['b']:.2f}]")
    print("\n(b) brute-force pure-HL secondary term F_HL = [HL4 + I(I-1) + 2 T3_HL - sum b^2 S^2]/Z vs fqr's tail")
    for q, n, fq in [(3, 5, None), (3, 7, 0.01821), (5, 5, -0.00820)]:
        r = brute_F_HL(q, n)
        print(f"  ({q},{n}): N {r['N']} I {r['I']} HL4 {r['HL4']:.3f} T3_HL {r['T3_HL']:.3f} sumb2S2 {r['sumb2S2']:.3f} Z {r['Z']:.4f}"
              f" -> F_HL = {r['F_HL']:+.5f}  (fqr tail {fq})  {r['secs']:.0f} s")
    print("\n(c) bookkeeping: H = lin_o + 2dT3 + tail - cross ; check H - sumE2 = phi")
    rows = []
    for (q, n), t in TABLE.items():
        H = t['lin_o'] + t['dT3'] + t['tail'] - t['cross']
        rows.append((q, n, n * math.log(q), t['E2'], H, t['phi'], t['tail'], t['lin_o'], t['dT3'], t['twobSE']))
        print(f"  ({q},{n}): lnN {n*math.log(q):6.2f}  sumE2 {t['E2']:.4f}  H {H:.4f}  H-E2 {H-t['E2']:+.4f} (phi {t['phi']:+.4f})"
              f"  pure-HL tail {t['tail']:+.4f}  lin_o {t['lin_o']:.4f}  2dT3 {t['dT3']:+.4f}  2sum bSE/Z {t['twobSE']:.4f}  lin_o/(2bSE) {t['lin_o']/t['twobSE']:.3f}")
    for (q, n), t in PARTIAL.items():
        print(f"  ({q},{n}): lnN {n*math.log(q):6.2f}  sumE2 {t['E2']:.4f}  phi {t['phi']}  2sum bSE/Z {t['twobSE']:.4f}")
    print("\n  fits on q = 3, odd n = 5..13 (H = sumE2 + phi):")
    pts = [(5, 0.03731, 0.023), (7, 0.14784, 0.02262), (9, 0.19631, 0.02850), (11, 0.23899, 0.02537), (13, 0.27603, 0.027)]
    for lo in (5, 7):
        xs = [n * math.log(3) for n, _, _ in pts if n >= lo]
        ym = [e for n, e, _ in pts if n >= lo]; yh = [e + p for n, e, p in pts if n >= lo]
        am, bm, em = fit_line(xs, ym); ah, bh, eh = fit_line(xs, yh)
        print(f"   n >= {lo}: measured a {am:.4f} b {bm:+.4f} (max err {em:.4f}); HL side a {ah:.4f} b {bh:+.4f} (max err {eh:.4f});"
              f" b_HL - b_meas {bh-bm:+.4f}, a_HL - a_meas {ah-am:+.4f}")
    print("  pure-HL tail at q = 3, n = 7, 9, 11:", [TABLE[(3, k)]['tail'] for k in (7, 9, 11)],
          " increments per lnN:", [(TABLE[(3, 9)]['tail'] - TABLE[(3, 7)]['tail']) / (2 * math.log(3)), (TABLE[(3, 11)]['tail'] - TABLE[(3, 9)]['tail']) / (2 * math.log(3))])
    print("  lin_o at q = 3 vs N^(-1/4):", [(TABLE[(3, k)]['lin_o'], 3 ** (-k / 4)) for k in (7, 9, 11)])

if __name__ == "__main__":
    main()

# ---------- 3-AP singular-series sum by generating function (checks fqr's T3_HL) ----------
def T3_HL_gf(q, n):
    """T3_HL = b3 sum_{g != 0, deg g < n} S_3({0, g, 2g}), b3 = I^3/N^2; q odd. Local factor (1 - nu/|P|)/(1 - 1/|P|)^3 with
    nu = 1 if P | g else 3. For q = 3 the linear primes force t(t+1)(t+2) | g."""
    N = q ** n; I = n_irr(q, n); b3 = I ** 3 / N ** 2
    logC = 0.0
    for d in range(1, DMAX + 1):
        P = float(q) ** d
        if q == 3 and d == 1:
            logC += 3 * (math.log1p(-1 / P) - 3 * math.log1p(-1 / P))   # the three linear primes divide g
        else:
            logC += pi_q(q, d) * (math.log1p(-3 / P) - 3 * math.log1p(-1 / P))
    C = math.exp(logC)
    dmin = 2 if q == 3 else 1
    kmax = n - 1 - (3 if q == 3 else 0)        # degree of the cofactor h
    if kmax < 0: return 0.0
    coef = [0.0] * (kmax + 1); coef[0] = 1.0
    for d in range(dmin, kmax + 1):
        P = q ** d
        r = (1 - 1 / P) / (1 - 3 / P) - 1
        for _ in range(pi_q(q, d)):
            for k in range(kmax, d - 1, -1):
                coef[k] += r * coef[k - d]
    acc = 0.0; tot = 0.0
    for k in range(kmax + 1):
        acc = acc * q + coef[k]; tot += acc
    return b3 * (q - 1) * C * tot

if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "t3":
    T3 = {(3, 7): (5616, 5230.858), (3, 9): (209616, 206749.157), (3, 11): (9328032, 9267064.071),
          (5, 5): (54608, 62745.662), (5, 6): (777960, 893371.637), (5, 7): (12626640, 14488913.698)}
    Zs = {(3, 7): 96965.6722, (3, 9): 4767311.5277, (3, 11): 259320516.2926, (5, 5): 388597.2459, (5, 6): 6653311.4509, (5, 7): 124532448.0404}
    for (q, n), (t3, fq) in T3.items():
        mine = T3_HL_gf(q, n)
        d2 = 2 * (t3 - mine) / Zs[(q, n)]
        F_fqr = TABLE[(q, n)]['tail']; D = TABLE[(q, n)]['dT3'] + F_fqr
        print(f"  ({q},{n}): T3 {t3}  T3_HL fqr {fq:.1f} (ratio {t3/fq:.4f})  T3_HL gf {mine:.1f} (ratio {t3/mine:.4f})"
              f"  -> 2dT3 corrected {d2:+.5f}; D {D:+.5f}; pure-HL F_HL corrected = D - 2dT3 = {D - d2:+.5f} (fqr split gave {F_fqr:+.5f})")
