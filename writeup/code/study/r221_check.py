#!/usr/bin/env python3
"""Round 221, independent check and verdicts.

usage: r221_check.py THEORY.json RUN.json OUT.json

Own code (plain Python integers, lists, fractions): Lambda by trial division, variances and pair counts from
the definitions, characters mod t^m by a searched discrete logarithm, L-functions by direct summation, zeros
by np.roots, singular series from the factorisation of each shift.  Then rules R1-R9 of
writeup/data/study/preregister/round221.txt.  Ends in PASS/FAIL lines; exit code 1 on any FAIL.
"""
import sys, json, math, cmath, itertools
from fractions import Fraction
import numpy as np

if len(sys.argv) != 4:
    sys.stderr.write(__doc__)
    sys.exit(2)
TH = json.load(open(sys.argv[1]))
RUN = json.load(open(sys.argv[2]))
OUT = {}
VERDICT = []


def verdict(name, ok, text):
    VERDICT.append((name, bool(ok)))
    print("%s %s  %s" % (name, "PASS" if ok else "FAIL", text), flush=True)


# ---------- own polynomial arithmetic: tuples of coefficients, low degree first, no trailing zeros ----------
def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def padd(a, b, q):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % q for i in range(n)])


def pmul(a, b, q):
    if not a or not b:
        return ()
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % q
    return trim(r)


def pdivmod(a, b, q):
    a = list(a)
    inv = pow(b[-1], q - 2, q)
    quo = [0] * max(len(a) - len(b) + 1, 0)
    while len(a) >= len(b):
        c = a[-1] * inv % q
        s = len(a) - len(b)
        quo[s] = c
        for i, y in enumerate(b):
            a[s + i] = (a[s + i] - c * y) % q
        while a and a[-1] == 0:
            a.pop()
    return trim(quo), tuple(a)


def monics(q, n):
    for c in itertools.product(range(q), repeat=n):
        yield tuple(c) + (1,)


def mobius(n):
    r, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            r = -r
        p += 1
    return -r if n > 1 else r


def npi(q, d):
    return sum(mobius(d // e) * q ** e for e in range(1, d + 1) if d % e == 0) // d


_irr = {}


def irreducibles(q, d):
    if (q, d) not in _irr:
        _irr[(q, d)] = [f for f in monics(q, d) if smallest_factor(f, q) == f]
    return _irr[(q, d)]


def smallest_factor(f, q):
    n = len(f) - 1
    for d in range(1, n // 2 + 1):
        for P in irreducibles(q, d):
            if not pdivmod(f, P, q)[1]:
                return P
    return f


def factor(f, q):
    out = {}
    while len(f) > 1:
        P = smallest_factor(f, q)
        out[P] = out.get(P, 0) + 1
        f = pdivmod(f, P, q)[0]
    return out


def Lam(f, q):
    if len(f) <= 1:
        return 0
    fa = factor(f, q)
    return len(next(iter(fa))) - 1 if len(fa) == 1 else 0


def lam_table(q, n):
    return {f: Lam(f, q) for f in monics(q, n)}


# ---------- R9a: Lambda, counts, S2 from the definition ----------
ok9 = True
small = {2: 10, 3: 6, 5: 4}
LT = {}
for q in (2, 3, 5):
    R = RUN[str(q)]
    for n in range(1, small[q] + 1):
        LT[(q, n)] = lam_table(q, n)
        ok9 &= len(irreducibles(q, n)) == npi(q, n) and sum(LT[(q, n)].values()) == q ** n
    for n in range(1, small[q] + 1):
        if str(n) not in R["S2"]:
            continue
        tab = LT[(q, n)]
        for h in range(n):
            H = q ** (h + 1)
            groups = {}
            for f, l in tab.items():
                groups[f[h + 1:]] = groups.get(f[h + 1:], 0) + l
            # variance over all A: every A of a group sees the same nu
            s2 = Fraction(sum((groups[f[h + 1:]] - H) ** 2 for f in tab), H)
            ok9 &= s2 == R["S2"][str(n)][h]
        ok9 &= sum(l * l for l in tab.values()) == R["L2"][str(n)]
verdict("R9a", ok9, "own Lambda (trial division): counts of irreducibles, sum Lambda = q^n, S2 and L2 of the run "
        "reproduced exactly for q=2 n<=10, q=3 n<=6, q=5 n<=4, all h")

# ---------- R9b: pair counts from the definition ----------
ok9b = True
for q, n in ((2, 8), (3, 5)):
    for Ks, RK in RUN[str(q)]["K"].items():
        K = tuple(int(c) for c in Ks)
        kap = len(K) - 1
        if (q, n + kap) not in LT:
            LT[(q, n + kap)] = lam_table(q, n + kap)
        tabn, tabb = LT[(q, n)], LT[(q, n + kap)]
        Kf = {f: pmul(K, f, q) for f in tabn if tabn[f]}
        bydeg = [0] * n          # bydeg[k] = sum over J of degree k; J = 0 separately
        j0 = sum(tabn[f] * tabb[g] for f, g in Kf.items())
        for k in range(n):
            tot = 0
            for c in itertools.product(range(q), repeat=k):
                for lead in range(1, q):
                    J = tuple(c) + (lead,)
                    tot += sum(tabn[f] * tabb[padd(g, J, q)] for f, g in Kf.items())
            bydeg[k] = tot
        acc = j0
        ok9b &= j0 == RK["J0"][str(n)]
        for h in range(n):
            acc += bydeg[h]
            ok9b &= acc == RK["P"][str(n)][h]
verdict("R9b", ok9b, "pair sums P_K(n, h) from the definition, J by J (q=2 n=8, q=3 n=5, six K each, all h) "
        "equal the run exactly")


# ---------- R9c: own characters, L-functions, zeros ----------
def group(q, m):
    gens = [j for j in range(1, m) if j % q]
    orders = []
    for j in gens:
        o = 1
        while j * o < m:
            o *= q
        orders.append(o)

    def mulmod(a, b):
        r = [0] * m
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if i + j < m:
                        r[i + j] = (r[i + j] + x * y) % q
        return tuple(r)
    one = tuple([1] + [0] * (m - 1))
    dlog = {}
    for ex in itertools.product(*[range(o) for o in orders]):
        r = one
        for j, e in zip(gens, ex):
            g = tuple([1] + [0] * (j - 1) + [1] + [0] * (m - j - 1))
            for _ in range(e):
                r = mulmod(r, g)
        dlog[r] = ex
    assert len(dlog) == q ** (m - 1)
    return orders, dlog


def zeros_side(q, m, nlist):
    """returns W[n] = sum over non-principal even chi mod t^m of |sum alpha^n|^2, the worst | |alpha| - sqrt q |,
    and the list of (conductor, phases) per character"""
    orders, dlog = group(q, m)
    elems = list(dlog.items())
    degs = [max(i for i, x in enumerate(r) if x) for r, _ in elems]
    W = {n: 0.0 for n in nlist}
    worst = 0.0
    chars = []
    for x in itertools.product(*[range(o) for o in orders]):
        if not any(x):
            continue
        coef = [0j] * m
        for (r, ex), dg in zip(elems, degs):
            coef[dg] += cmath.exp(2j * math.pi * sum(Fraction(a * b, o) for a, b, o in zip(x, ex, orders)))
        D = max(k for k in range(m) if abs(coef[k]) > 1e-6)
        roots = list(np.roots(coef[:D + 1]))
        i1 = min(range(len(roots)), key=lambda i: abs(roots[i] - 1))
        assert abs(roots[i1] - 1) < 1e-5
        al = np.array(roots[:i1] + roots[i1 + 1:])
        if len(al):
            worst = max(worst, float(np.abs(np.abs(al) - math.sqrt(q)).max()))
        for n in nlist:
            W[n] += abs((al ** n).sum()) ** 2 if len(al) else 0.0
        chars.append((D + 1, np.angle(al), tuple(np.round(coef, 6))))
    return W, worst, chars


ok9c = True
worst_all = 0.0
MULT = {}
for q, mm in ((2, 7), (3, 5), (5, 4)):
    R = RUN[str(q)]
    nlist = [int(n) for n in R["S2"]]
    for m in range(3, mm + 1):
        W, worst, chars = zeros_side(q, m, nlist)
        worst_all = max(worst_all, worst)
        for n in nlist:
            if n >= m:
                ok9c &= abs(W[n] - q ** (m - 1) * R["S2"][str(n)][n - m]) <= 1e-6 * q ** (n + m)
        # mean over n of the off-diagonal part at fixed m: (sum over chi of |sum_j e^{i n theta_j}|^2 - N) / q^(m-1)
        ns = np.arange(1, 4001)
        off = 0.0
        ncoinc = 0
        for c, th, _ in chars:
            if len(th) >= 2:
                tr = np.exp(1j * np.outer(ns, th)).sum(1)
                off += float((np.abs(tr) ** 2).mean() - len(th))
                dd = np.abs(np.exp(1j * th)[:, None] - np.exp(1j * th)[None, :]) + np.eye(len(th))
                ncoinc += int(dd.min() < 1e-4)
        MULT["%d,%d" % (q, m)] = [off / q ** (m - 1), ncoinc, len(chars), len(set(c[2] for c in chars))]
verdict("R9c", ok9c and worst_all < 1e-6, "own characters (searched discrete logarithm), L by direct summation, "
        "zeros by np.roots: q^-(2(m-1)) sum |sum alpha^n|^2 = Var for m <= 7, 5, 4 (q = 2, 3, 5), all n of the "
        "run; max | |alpha| - sqrt q | = %.1e" % worst_all)
OUT["mean_off_fixed_m"] = MULT


# ---------- R9d: own singular series ----------
def local_consts(q):
    lc2 = 0.0
    for d in range(1, 200):
        if q ** d == 2:
            continue
        lc2 += npi(q, d) * math.log1p(-1.0 / (q ** d - 1) ** 2)
    return math.exp(lc2)          # product of a_P over the primes with |P| > 2


def S_of(g, q, cprod):
    """S(g) for a non-zero polynomial g (any leading coefficient)"""
    inv = pow(g[-1], q - 2, q)
    g = tuple(x * inv % q for x in g)
    fa = factor(g, q)
    val = cprod
    if q == 2:
        if (0, 1) not in fa or (1, 1) not in fa:
            return 0.0
        val *= 4.0
    for P in fa:
        n = q ** (len(P) - 1)
        if n > 2:
            val *= (n / (n - 1.0)) / (1 - 1.0 / (n - 1) ** 2)
    return val


ok9d = True
worst_d = 0.0
for q, kmax in ((2, 4), (3, 2), (5, 2)):
    cp = local_consts(q)
    worst_d = max(worst_d, abs((0.0 if q == 2 else cp) - TH[str(q)]["C2"]))
    for k in range(kmax + 1):
        t = (q - 1) * sum(S_of(g, q, cp) - 1 for g in monics(q, k))
        worst_d = max(worst_d, abs(t - TH[str(q)]["T1"][k]))
    for Ks, r in TH[str(q)]["K"].items():
        K = tuple(int(c) for c in Ks)
        for k in range(kmax + 1):
            t = 0.0
            for g in monics(q, k):
                if len(K) > 1 and any(not pdivmod(g, P, q)[1] for P in factor(K, q)):
                    t += -1.0
                else:
                    t += S_of(pmul(g, K, q), q, cp) - 1
            worst_d = max(worst_d, abs((q - 1) * t - r["TK"][k]))
        worst_d = max(worst_d, abs(r["total_k<60"] + r["Lambda"]))
ok9d = worst_d < 1e-8
verdict("R9d", ok9d, "own singular series (factorisation of every shift): C_2, T_1(k), T_K(k) for k <= 4, 2, 2 "
        "and the totals -Lambda(K): max difference %.1e" % worst_d)


# ---------- the registered rules on the full run ----------
def sig2(q, m):
    return sum((q - 1) * q ** (c - 2) * (c - 2) * (c - 3) for c in range(3, m + 1))


def sigma_v(q, m):
    return math.sqrt(2 * sig2(q, m)) / q ** (m - 1)


def sigma_K(q, m, kap):
    return q ** (kap / 2) * math.sqrt(sig2(q, m)) / q ** (m - 1)


ok1 = ok2 = ok3 = True
w2 = w3 = 0.0
n2 = n3 = 0
for q in (2, 3, 5):
    R = RUN[str(q)]
    mmax = R["mmax"]
    for ns, row in R["S2"].items():
        n = int(ns)
        ok1 &= row[n - 1] == 0 and row[n - 2] == 0 and row[n - 3] == (q - 1) * q ** (n - 1)
        ok3 &= R["L2"][ns] == sum(d * d * npi(q, d) for d in range(1, n + 1) if n % d == 0)
        wp = R["Wprim"][ns]
        for m in range(3, min(n, mmax) + 1):
            d = abs(sum(wp[2:m + 1]) - q ** (m - 1) * row[n - m]) / q ** (n + m)
            w2 = max(w2, d)
            n2 += 1
        for c in range(n + 2, mmax + 1):
            d = abs(wp[c] - (q - 1) * q ** (c - 2) * R["L2"][ns]) / q ** (n + c)
            w3 = max(w3, d)
            n3 += 1
verdict("R1", ok1, "S2(n, n-1) = S2(n, n-2) = 0 and S2(n, n-3) = (q-1) q^(n-1), integers, every (q, n)")
verdict("R2", w2 <= 1e-8, "zero side = enumeration: max |sum |T_n|^2 - q^(m-1) S2| / q^(n+m) = %.1e over %d cells"
        % (w2, n2))
verdict("R3", ok3 and w3 <= 1e-8, "ramp: primitive characters of conductor t^c, c >= n+2: max scaled difference "
        "%.1e over %d cells; L2(n) = sum d^2 pi(d) exact" % (w3, n3))

w4 = 0.0
n4 = 0
for q in (2, 3):
    R = RUN[str(q)]
    for Ks, RK in R["K"].items():
        kap = len(Ks) - 1
        for ns, rowP in RK["P"].items():
            n = int(ns)
            for h in range(n):
                z = RK["Z"][ns][h]
                if z is None:
                    continue
                m = n + kap - h
                sc = q ** (n + m + kap)
                w4 = max(w4, abs(z[0] - q ** (m - 1) * (rowP[h] - q ** (n + h + 1))) / sc, abs(z[1]) / sc)
                n4 += 1
verdict("R4", w4 <= 1e-8 and n4 > 0, "pairs (f, Kf + J): character sum = enumeration, max scaled difference %.1e "
        "over %d cells" % (w4, n4))

# R5, R6
OUT["R5"] = {}
ok5 = ok6 = True
corr = {}
for q in (2, 3, 5):
    R = RUN[str(q)]
    T1 = TH[str(q)]["T1"]
    zs = []
    worst = (0, None)
    for ns, row in R["S2"].items():
        n = int(ns)
        for h in range(0, n - 3):
            v = Fraction(row[h], q ** n)
            pred = R["L2"][ns] / q ** n - 1 + sum(T1[:h + 1]) + q ** (h + 2 - n) / (q - 1)
            z = (float(v) - pred) / sigma_v(q, n - h)
            zs.append(z)
            if abs(z) > abs(worst[0]):
                worst = (z, (n, h))
    zs = np.array(zs)
    rms = float(np.sqrt((zs ** 2).mean()))
    ok5q = abs(worst[0]) <= 5 and rms <= 2
    ok5 &= ok5q
    OUT["R5"][q] = {"cells": len(zs), "max_abs_z": worst[0], "at": worst[1], "rms": rms,
                    "frac_gt_3": float((np.abs(zs) > 3).mean())}
    print("   R5 q=%d: %d cells, max |z| = %.2f at (n, h) = %s, rms z = %.3f, mean z = %+.3f, share |z| > 3: %.3f"
          % (q, len(zs), abs(worst[0]), worst[1], rms, zs.mean(), (np.abs(zs) > 3).mean()))
    n = max(int(x) for x in R["S2"])
    v0 = R["S2"][str(n)][0] / q ** n
    D0 = (n - 2) - 1 / (q - 1) + q ** (2 - n) / (q - 1)
    eps = n - R["L2"][str(n)] / q ** n
    sg = sigma_v(q, n)
    tau0 = TH[str(q)]["tau"][0]
    ok6q = abs(v0 - D0) > 5 * sg and abs(v0 - D0 - (tau0 - eps)) <= 5 * sg
    ok6 &= ok6q
    print("   R6 q=%d n=%d h=0: v - D_q = %+.5f, tau_0 - eps_n = %+.5f, sigma_v = %.5f (%.1f sigma from 0)"
          % (q, n, v0 - D0, tau0 - eps, sg, abs(v0 - D0) / sg))
    corr[q] = [[h, R["S2"][str(n)][h] / q ** n - (n - h - 2), -1 / (q - 1) + TH[str(q)]["tau"][h],
                sigma_v(q, n - h)] for h in range(0, min(8, n - 3))]
verdict("R5", ok5, "blind: v(n, h) against Hardy-Littlewood plus background, |z| <= 5 and rms <= 2 for each q")
verdict("R6", ok6, "control: the diagonal alone fails at h = 0 (more than 5 sigma), and v - D_q = tau_0 - eps_n "
        "within 5 sigma")
OUT["correction_table"] = corr
print("   fixed-q correction v - (n - h - 2) at the largest n (observed, predicted -1/(q-1) + tau_h, sigma):")
for q in corr:
    print("     q=%d: " % q + "; ".join("h=%d %+.4f / %+.4f (%.4f)" % tuple(r) for r in corr[q]))

# R7, R8
OUT["R7"] = {}
ok7 = ok8 = True
n8 = 0
for q in (2, 3):
    R = RUN[str(q)]
    zs = []
    worst = (0, None)
    for Ks, RK in R["K"].items():
        kap = len(Ks) - 1
        TK = TH[str(q)]["K"][Ks]["TK"]
        lamK = RK["Lambda"]
        for ns, rowP in RK["P"].items():
            n = int(ns)
            for h in range(n):
                m = n + kap - h
                if m < 4:
                    continue
                c = rowP[h] / q ** n - q ** (h + 1)
                pred = -1 + sum(TK[:h + 1]) + q ** (h + 1 - n) + RK["J0"][ns] / q ** n
                sg = sigma_K(q, m, kap)
                z = (c - pred) / sg
                zs.append(z)
                if abs(z) > abs(worst[0]):
                    worst = (z, (Ks, n, h))
                if lamK >= 1 and 10 * sg < lamK:
                    n8 += 1
                    ok8 &= abs(c - (pred + lamK)) > 5 * sg
    zs = np.array(zs)
    rms = float(np.sqrt((zs ** 2).mean()))
    ok7 &= abs(worst[0]) <= 5 and rms <= 2
    OUT["R7"][q] = {"cells": len(zs), "max_abs_z": worst[0], "at": worst[1], "rms": rms}
    print("   R7 q=%d: %d cells, max |z| = %.2f at (K, n, h) = %s, rms z = %.3f, mean z = %+.3f"
          % (q, len(zs), abs(worst[0]), worst[1], rms, zs.mean()))
verdict("R7", ok7, "blind: pairs (f, Kf + J) against Hardy-Littlewood plus background, |z| <= 5 and rms <= 2")
verdict("R8", ok8 and n8 > 0, "control: without the line mass -Lambda(K) the prediction fails in all %d cells "
        "with 10 sigma < Lambda(K)" % n8)

# ---------- reported, not rules ----------
print("Reported (no rules):")
ff = {}
for q in (2, 3, 5):
    R = RUN[str(q)]
    mmax = R["mmax"]
    rows = []
    for j in range(1, 7):                      # n = N + j
        best = None
        for c in range(mmax, 3, -1):
            N = c - 2
            n = N + j
            if str(n) in R["Wprim"] and str(n) in R["L2"]:
                cnt = (q - 1) * q ** (c - 2)
                ffv = R["Wprim"][str(n)][c] / cnt / q ** n
                eps = n - R["L2"][str(n)] / q ** n
                pred = (1 - TH[str(q)]["C2"]) if j == 1 else TH[str(q)]["kappa"][j - 2]
                best = [j, N, n, ffv - N + eps, pred, math.sqrt(2.0 * N * (N - 1) / cnt)]
                break
        if best:
            rows.append(best)
    ff[q] = rows
    print("   form factor of the primitive characters, q=%d (n - N; N; observed K - N + eps_n; predicted; noise): "
          % q + "; ".join("%d: N=%d %+.4f / %+.4f (%.4f)" % (r[0], r[1], r[3], r[4], r[5]) for r in rows))
OUT["form_factor"] = ff
perJ = {}
for q in (2, 3):
    cp = local_consts(q)
    R = RUN[str(q)]
    for Ks, RK in R["K"].items():
        K = tuple(int(c) for c in Ks)
        kap = len(K) - 1
        n = max(int(x) for x in RK["P"])
        worst = 0.0
        PK = factor(K, q)
        for Js, cnt in RK["perJ"].items():
            J = int(Js)
            if J == 0:
                continue
            g = trim([(J // q ** i) % q for i in range(3)])
            if any(not pdivmod(g, P, q)[1] for P in PK):
                s = 0.0
            else:
                s = S_of(pmul(g, K, q), q, cp)
            worst = max(worst, abs(cnt / q ** n - s))
        perJ["%d:%s" % (q, Ks)] = [n, worst, worst * q ** (n / 2) / n]
        print("   per J (deg J <= 2), q=%d K=%s n=%d: max |count/q^n - S_K(J)| = %.5f = %.3f n q^(-n/2)"
              % (q, Ks, n, worst, worst * q ** (n / 2) / n))
OUT["perJ"] = perJ
for key, (off, nc, ntot, ndist) in MULT.items():
    print("   mean over n <= 4000 of Off/H at fixed (q, m) = (%s): %+.5f; characters with coinciding zeros: %d of %d;"
          " distinct L-polynomials: %d" % (key, off, nc, ntot, ndist))
print("Post hoc (not registered): R5 with sigma_v multiplied by sqrt(q - 1) (the substitution t -> ct, c in F_q^*,"
      " permutes the even characters and keeps L(u, chi): q - 1 characters share each L-function)")
PH = {}
for q in (2, 3, 5):
    R = RUN[str(q)]
    T1 = TH[str(q)]["T1"]
    zs, hs = [], []
    for ns, row in R["S2"].items():
        n = int(ns)
        for h in range(0, n - 3):
            pred = R["L2"][ns] / q ** n - 1 + sum(T1[:h + 1]) + q ** (h + 2 - n) / (q - 1)
            zs.append((row[h] / q ** n - pred) / (sigma_v(q, n - h) * math.sqrt(q - 1)))
            hs.append(h)
    zs, hs = np.array(zs), np.array(hs)
    PH[q] = [float(np.abs(zs).max()), float(np.sqrt((zs ** 2).mean())), float(zs.mean()),
             float(zs[hs <= 2].mean()), float(zs[hs > 2].mean())]
    print("   q=%d: max |z| = %.2f, rms = %.3f, mean = %+.3f (h <= 2: %+.3f, h > 2: %+.3f)" % ((q,) + tuple(PH[q])))
OUT["posthoc_R5_sqrt_q_minus_1"] = PH
OUT["verdicts"] = VERDICT
json.dump(OUT, open(sys.argv[3], "w"), indent=1, default=str)
bad = [n for n, ok in VERDICT if not ok]
print("TOTAL %s (%d of %d)" % ("PASS" if not bad else "FAIL: " + ", ".join(bad), len(VERDICT) - len(bad), len(VERDICT)))
sys.exit(1 if bad else 0)
