#!/usr/bin/env python3
"""Independent checks for FQ_LEGENDRE_24DEC.md (synthesis note).

Own implementation (no repo code): polynomials over F_q as coefficient tuples
(low degree first), Jacobi symbol (f/g) for squarefree g by the Euler criterion
per irreducible factor of g, L-polynomial of chi_g by direct enumeration.

Checks:
  A. Corollary n = 3: Pi(3,3) = I_3 (q^2 + 1 - I_3) at q = 3, 5, 7.
  B. Sum rule (Theorem 2'): sum_{d<=n} Pi(n,d) = 0 at q = 3, n = 3, 5 (Pi(n,0) = I^2 - I).
  C. Identity (I): n S_g(n) = s_1 - s_n (power sums of the inverse roots of P_g)
     for 5 random squarefree g of degree 3, 4, 5 at q = 3, n = 3 (and n = 5 at degree 3, 4).
  D. Theorem 1: Pi(n,n+1) = q Pi(n,n) at (q,n) = (3,3), (5,3).
  E. Theorem 7 first identity: sum_d s_d u^d = L(u,chi_N)(1-qu^2)/prod_{P|N}(1-u^{2 deg P})
     for N = f f' (degree 6, q = 3) and one composite N = h f' (h quartic with two factors).
  F. Lemma: E_USp(2G)[(tr U^n)^2] = 2G for n >= 2G, G = 1, 2 (Weyl grid).
  G. Plateau exactness at n = 3: Pi(3,5) = -(q-1) q I_3 (I_3 - 1) at q = 3, 5.
"""
import itertools, random, sys
import numpy as np

# ---------- polynomial arithmetic over F_q ----------
def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)

def pmul(a, b, q):
    if not a or not b:
        return ()
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % q
    return trim(r)

def pmod(a, m, q):
    a = list(a)
    dm = len(m) - 1
    inv = pow(m[-1], q - 2, q)
    while len(a) - 1 >= dm and a:
        c = (a[-1] * inv) % q
        s = len(a) - 1 - dm
        for i, y in enumerate(m):
            a[s + i] = (a[s + i] - c * y) % q
        a = list(trim(a))
    return tuple(a)

def ppow_mod(a, e, m, q):
    r = (1,)
    a = pmod(a, m, q)
    while e:
        if e & 1:
            r = pmod(pmul(r, a, q), m, q)
        a = pmod(pmul(a, a, q), m, q)
        e >>= 1
    return r

def monics(deg, q):
    for low in itertools.product(range(q), repeat=deg):
        yield tuple(low) + (1,)

def deg(a):
    return len(a) - 1

def irreducibles_upto(D, q):
    """dict degree -> list of monic irreducibles, by sieving."""
    irr = {d: [] for d in range(1, D + 1)}
    for d in range(1, D + 1):
        for f in monics(d, q):
            ok = True
            for e in range(1, d // 2 + 1):
                for P in irr[e]:
                    if pmod(f, P, q) == ():
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                irr[d].append(f)
    return irr

def factor_sqfree(g, irr, q):
    """irreducible factors of g, or None if not squarefree."""
    facs = []
    rest = g
    d = deg(g)
    for e in range(1, d + 1):
        for P in irr[e]:
            if deg(rest) < e:
                break
            if pmod(rest, P, q) == ():
                facs.append(P)
                # divide
                quot = pdiv(rest, P, q)
                if pmod(quot, P, q) == ():
                    return None
                rest = quot
    return facs

def pdiv(a, m, q):
    a = list(a)
    dm = len(m) - 1
    inv = pow(m[-1], q - 2, q)
    out = [0] * (len(a) - dm)
    while len(a) - 1 >= dm and a:
        c = (a[-1] * inv) % q
        s = len(a) - 1 - dm
        out[s] = c
        for i, y in enumerate(m):
            a[s + i] = (a[s + i] - c * y) % q
        a = list(trim(a))
    return trim(out)

def legendre_P(f, P, q):
    """(f/P) by Euler's criterion, P irreducible."""
    r = pmod(f, P, q)
    if r == ():
        return 0
    e = (q ** deg(P) - 1) // 2
    s = ppow_mod(r, e, P, q)
    if s == (1,):
        return 1
    if s == (q - 1,):
        return -1
    raise RuntimeError("Euler criterion failed")

def jacobi(f, facs, q):
    r = 1
    for P in facs:
        s = legendre_P(f, P, q)
        if s == 0:
            return 0
        r *= s
    return r

# ---------- the objects ----------
def S_and_Pi(q, n, d, irr):
    """returns (list of S_g(n), Pi(n,d)) over squarefree monic g of degree d."""
    I = irr[n]
    Pi = 0
    Ss = []
    gs = []
    for g in monics(d, q):
        facs = factor_sqfree(g, irr, q)
        if facs is None:
            continue
        S = 0
        coprime = 0
        for f in I:
            s = jacobi(f, facs, q)
            S += s
            if s != 0:
                coprime += 1
        Pi += S * S - coprime
        Ss.append(S)
        gs.append((g, facs, S))
    return gs, Pi

def Lpoly(facs, q, degN):
    """coefficients c_j of L(u, chi_N) = sum_h chi_N(h) u^deg h, j = 0..degN-1."""
    c = [1]
    for j in range(1, degN):
        c.append(sum(jacobi(h, facs, q) for h in monics(j, q)))
    return c

def newton_power_sums(pcoef, maxm):
    """P(u) = sum_k p_k u^k = prod (1 - alpha_j u); return s_m = sum alpha_j^m, m = 1..maxm."""
    # e_k = (-1)^k p_k
    K = len(pcoef) - 1
    e = [((-1) ** k) * pcoef[k] for k in range(K + 1)]
    s = [0] * (maxm + 1)
    for m in range(1, maxm + 1):
        tot = 0
        for i in range(1, min(m, K) + 1):
            tot += ((-1) ** (i - 1)) * e[i] * (s[m - i] if m - i > 0 else m)
        # Newton: s_m = sum_{i=1}^{m-1} (-1)^{i-1} e_i s_{m-i} + (-1)^{m-1} m e_m
        tot = 0
        for i in range(1, m):
            if i <= K:
                tot += ((-1) ** (i - 1)) * e[i] * s[m - i]
        if m <= K:
            tot += ((-1) ** (m - 1)) * m * e[m]
        s[m] = tot
    return s

def polydiv_1mu(c):
    """divide sum c_j u^j by (1 - u): returns p with (1-u) p = c (exact), p_j = sum_{i<=j} c_i, must end with 0."""
    p = []
    acc = 0
    for x in c:
        acc += x
        p.append(acc)
    assert p[-1] == 0, "not divisible by 1-u"
    return p[:-1]

def main():
    out = []
    def log(s):
        print(s); out.append(s)

    # A, D, G
    for q in (3, 5, 7):
        irr = irreducibles_upto(6, q)
        I3 = len(irr[3])
        assert I3 == (q ** 3 - q) // 3
        _, Pi33 = S_and_Pi(q, 3, 3, irr)
        log(f"A q={q}: Pi(3,3) = {Pi33}, I_3(q^2+1-I_3) = {I3 * (q*q + 1 - I3)}, equal: {Pi33 == I3 * (q*q+1-I3)}")
        if q <= 5:
            _, Pi34 = S_and_Pi(q, 3, 4, irr)
            log(f"D q={q}: Pi(3,4) = {Pi34}, q Pi(3,3) = {q*Pi33}, equal: {Pi34 == q*Pi33}")
            _, Pi35 = S_and_Pi(q, 3, 5, irr)
            log(f"G q={q}: Pi(3,5) = {Pi35}, -(q-1) q I_3 (I_3-1) = {-(q-1)*q*I3*(I3-1)}, equal: {Pi35 == -(q-1)*q*I3*(I3-1)}")

    # B: sum rule at q = 3, n = 3, 5
    q = 3
    irr = irreducibles_upto(8, q)
    for n in (3, 5):
        I = len(irr[n])
        tot = I * I - I
        parts = [tot]
        for d in range(1, n + 1):
            _, Pi = S_and_Pi(q, n, d, irr)
            parts.append(Pi)
            tot += Pi
        log(f"B q=3 n={n}: Pi(n,0..n) = {parts}, sum = {tot}")

    # C: identity (I) on random squarefree g
    random.seed(1)
    for n in (3, 5):
        for d in (3, 4, 5):
            if n == 5 and d == 5:
                continue
            gs, _ = S_and_Pi(q, n, d, irr)
            sample = random.sample(gs, 5)
            for g, facs, S in sample:
                c = Lpoly(facs, q, d)          # degree d-1 polynomial
                eps = 1 if d % 2 == 0 else 0
                p = polydiv_1mu(c) if eps else c
                s = newton_power_sums(p, n)
                lhs = n * S
                rhs = s[1] - s[n]
                log(f"C q=3 n={n} d={d} g={g}: n S_g = {lhs}, s_1 - s_n = {rhs}, equal: {lhs == rhs}")

    # E: Theorem 7 generating function, N = f f' (deg 6) and N = h f' composite
    f1, f2 = irr[3][0], irr[3][1]
    N1 = pmul(f1, f2, q)
    hq = pmul(irr[1][0], irr[3][2], q)      # quartic with a linear and a cubic factor
    N2 = pmul(hq, irr[2][0], q)             # degree 6: factors of degree 1, 3, 2
    for label, N, facs in (("ff'", N1, [f1, f2]), ("composite", N2, [irr[1][0], irr[3][2], irr[2][0]])):
        D = deg(N) // 2
        c = Lpoly(facs, q, deg(N))          # L has degree deg N - 1
        # squarefree sums s_d by enumeration, d <= 2D
        s_direct = [1]
        for d in range(1, 2 * D + 1):
            tot = 0
            for g in monics(d, q):
                fg = factor_sqfree(g, irr, q)
                if fg is None:
                    continue
                tot += jacobi(N, fg, q) if False else jacobi(g, facs, q) * (1 if (deg(N) % 2 == 0) else 1)
            s_direct.append(tot)
        # generating function: L(u)(1-qu^2)/prod(1-u^{2 deg P}) as power series to u^{2D}
        ser = [0] * (2 * D + 1)
        for j, x in enumerate(c):
            if j <= 2 * D:
                ser[j] += x
            if j + 2 <= 2 * D:
                ser[j + 2] -= q * x
        for P in facs:
            e = 2 * deg(P)
            new = ser[:]
            for k in range(e, 2 * D + 1):
                new[k] += new[k - e]
            ser = new
        log(f"E N={label} deg {deg(N)}: s_d direct = {s_direct}, series = {ser}, equal: {s_direct == ser}; T(N)=sum_{{d<=D}} s_d = {sum(s_direct[:D+1])}")

    # F: Lemma on a Weyl grid
    for G in (1, 2):
        M = 400 if G == 1 else 120
        th = (np.arange(M) + 0.5) * np.pi / M
        grids = np.meshgrid(*([th] * G), indexing="ij")
        w = np.ones_like(grids[0])
        for i in range(G):
            w *= np.sin(grids[i]) ** 2
            for j in range(i + 1, G):
                w *= (np.cos(grids[i]) - np.cos(grids[j])) ** 2
        w /= w.sum()
        vals = []
        for n in range(1, 2 * G + 4):
            tr = sum(2 * np.cos(n * grids[i]) for i in range(G))
            vals.append(round(float((w * tr ** 2).sum()), 3))
        log(f"F USp({2*G}): E[(tr U^n)^2], n=1..{2*G+3}: {vals}  (expect 2G={2*G} for n>={2*G})")

    open("/tmp/claude-1000/s/687288074341/scratchpad/fq_synthesis/check_synthesis.log", "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
