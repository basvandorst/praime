"""Independent check of Theorem 4 of the generated monograph of 19 Dec 2026 ("Local Residue Conservation
in F_q[t]") against brute force, and against the X31/X33 statistics of this repo.

Setting: monic polynomials f of degree n over F_q (N = q^n), shifts h != 0 of degree < n, linear primes
P = t - a (a in F_q), k_lin(h) = #{a : h(a) = 0} = number of distinct linear factors of h.

Layer 1 (residue classes).  Lambda-weighted count of degree-n prime powers in class c mod P:
    N_0 = 1 (only f = P^n), N_c = (q^n - 1)/(q - 1) for c != 0   [exact, since L(u, chi) = 1 for chi mod P].
Also the unweighted irreducible counts per class (not uniform: prime squares land in the squares).

Layer 2 (pair sums).  Lambda-weighted psi_2(h) = sum_f Lambda(f) Lambda(f + h); unweighted A(h) =
#{f : f, f + h irreducible}; singular series S(h) = prod_P (1 - nu_P(h)/|P|) / (1 - 1/|P|)^2, nu_P = 1 if P | h
else 2 (primes of degree > deg h in closed form).  E(h) = A(h) - base S(h), base = I^2 / N (X31's definition).
The monograph claims, per linear P:
    (1/N) sum_{P | h} psi_2(h) - sum_{P | h} S(h) = 0,     (1/N) sum_{P !| h} psi_2(h) - sum_{P !| h} S(h) = q/(q-1).
We compute both sides exactly (S to 1e-12), weighted and unweighted, and the profile over k_lin.
Sanity: X31's sum rule sum_{h != 0} S(h) = q^n - n - q/(q-1).

Layer 3 (the "collapse 9.000 -> -0.141 on k_lin = 0").  The pair excess per class k_lin, in X31's units
sum_{h in class} E(h) / base (total q/(q-1)), is printed; X33 found the whole excess on k_lin = 2 at (3,9), (3,11).
If the k_lin = 0 class carries no pair excess, superposition predicts a four-point excess of 0 there, not 9,
and a "collapse" is nothing beyond that.  The 2.7 % residual of X33 is defined beyond superposition and sits
in every class (its profile is in CYCLES_x33.md); this script does not recompute the four-point term.

Run: python3 monograph_thm4_check.py  (q, n pairs in PAIRS; about a minute)."""
import itertools, sys, time
import numpy as np
from fractions import Fraction

PAIRS = [(3, 5), (3, 6), (3, 7), (3, 9), (5, 4), (5, 5)] if len(sys.argv) < 2 else [(3, 7), (5, 5)]
DMAX = 80   # singular-series tail in closed form up to this degree (relative error < q^-DMAX)

def polymulmod(a, b, q):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % q
    return r

def polymod(a, m, q):
    a = list(a); dm = len(m) - 1
    for i in range(len(a) - 1, dm - 1, -1):
        c = a[i]
        if c:
            for j in range(dm + 1):
                a[i - dm + j] = (a[i - dm + j] - c * m[j]) % q
    return a[:dm] if dm > 0 else []

def is_zero(a): return not any(a)

def irreducibles_by_degree(q, dmax):
    """Lists of monic irreducibles (coefficient lists low->high) of each degree <= dmax, by trial division."""
    irr = {0: []}
    for d in range(1, dmax + 1):
        lst = []
        for low in itertools.product(range(q), repeat=d):
            f = list(low) + [1]
            ok = True
            for e in range(1, d // 2 + 1):
                for p in irr[e]:
                    if is_zero(polymod(f, p, q)): ok = False; break
                if not ok: break
            if ok: lst.append(f)
        irr[d] = lst
    return irr

def poly_pow(p, k, q):
    r = [1]
    for _ in range(k): r = polymulmod(r, p, q)
    return r

def index_of(f, q, n):
    return sum(int(f[k]) * q ** k for k in range(n))

def main():
    for q, n in PAIRS:
        t0 = time.time()
        N = q ** n
        irr = irreducibles_by_degree(q, n)
        I = len(irr[n])
        # Lambda on monic degree n: irreducible -> n; P^k with deg P = n/k -> n/k
        Lam = np.zeros(N); Irr = np.zeros(N, dtype=np.int64)
        for f in irr[n]:
            Lam[index_of(f, q, n)] = n; Irr[index_of(f, q, n)] = 1
        for k in range(2, n + 1):
            if n % k: continue
            for p in irr[n // k]:
                Lam[index_of(poly_pow(p, k, q), q, n)] = n // k
        # digits of every index, for the shift map f -> f + h
        idx = np.arange(N)
        digits = np.array([(idx // q ** k) % q for k in range(n)]).T      # N x n
        powers = np.array([q ** k for k in range(n)])
        # linear primes: P_a = t - a ; h(a) = 0 test and f mod P_a = f(a)
        def eval_at(a, dig):
            return (dig @ np.array([pow(a, k, q) for k in range(n)]) + pow(a, n, q)) % q   # monic degree n
        def eval_h_at(a, dig):
            return (dig @ np.array([pow(a, k, q) for k in range(n)])) % q                 # degree < n
        print(f"\n===== q = {q}, n = {n}: N = {N}, I = {I} irreducibles, {time.time()-t0:.1f} s setup")
        # ---- Layer 1: residue classes mod each linear P
        for a in range(q):
            vals = eval_at(a, digits)
            lamcls = [Lam[vals == c].sum() for c in range(q)]
            irrcls = [int(Irr[vals == c].sum()) for c in range(q)]
            pred = [(N - 1) / (q - 1)] * q; pred[0] = 1
            ok = all(abs(lamcls[c] - pred[c]) < 1e-9 for c in range(q))
            print(f"  P = t-{a}: Lambda-weighted classes {[int(v) for v in lamcls]} predicted {[int(v) for v in pred]} {'OK' if ok else 'FAIL'};"
                  f" unweighted irreducibles per class {irrcls}")
        # ---- singular series S(h) for every nonzero h of degree < n
        # primes of degree <= n-1 enumerated; tail d >= n in closed form with pi_q(d)
        def pi_q(d):
            s = 0
            for e in range(1, d + 1):
                if d % e: continue
                m = d // e; x = m; mu = 1
                p = 2
                while p * p <= x:
                    if x % p == 0:
                        x //= p
                        if x % p == 0: mu = 0; break
                        mu = -mu
                    p += 1
                if mu and x > 1: mu = -mu
                s += mu * q ** e
            return s // d
        tail = 1.0
        for d in range(n, DMAX + 1):
            P = float(q) ** d
            tail *= (1 - 1 / (P - 1) ** 2) ** pi_q(d)
        hidx = np.arange(1, N)                       # h != 0, degree < n
        hdig = digits[1:]                            # digits of h (degree < n: no leading 1)
        S = np.full(N - 1, tail)
        for d in range(1, n):
            P = float(q) ** d
            for p in irr[d]:
                # h divisible by p: polymod of h by p is zero; vectorised via evaluation is only possible for linear p,
                # so do it by the index arithmetic: enumerate multiples of p of degree < n
                mult = np.zeros(N, dtype=bool)
                for low in itertools.product(range(q), repeat=n - d):
                    g = list(low)
                    prod = polymulmod(g, p, q) if any(g) else [0]
                    mult[index_of(prod + [0] * n, q, n)] = True
                mult[0] = False
                div = mult[1:]
                S[div] *= (1 - 1 / P) / (1 - 1 / P) ** 2
                S[~div] *= (1 - 2 / P) / (1 - 1 / P) ** 2
        sumrule = S.sum(); pred_rule = N - n - q / (q - 1)
        print(f"  sum_h S(h) = {sumrule:.6f}; X31 sum rule q^n - n - q/(q-1) = {pred_rule:.6f}; diff {sumrule - pred_rule:+.2e}")
        # ---- pair sums
        psi2 = np.zeros(N - 1); A = np.zeros(N - 1)
        for j, h in enumerate(hidx):
            sh = ((digits + hdig[j]) % q) @ powers      # index of f + h
            psi2[j] = (Lam * Lam[sh]).sum()
            A[j] = (Irr * Irr[sh]).sum()
        base = I * I / N
        E = A - base * S
        klin = np.zeros(N - 1, dtype=int)
        for a in range(q):
            klin += (eval_h_at(a, hdig) == 0)
        print(f"  Lambda-weighted: (1/N) sum psi_2 - sum S over all h = {psi2.sum()/N - S.sum():+.5f}; "
              f"unweighted sum E / base = {E.sum() / base:+.4f} (X31: q/(q-1) = {q/(q-1):.4f})")
        for a in range(q):
            divides = (eval_h_at(a, hdig) == 0)
            w_div = psi2[divides].sum() / N - S[divides].sum()
            w_not = psi2[~divides].sum() / N - S[~divides].sum()
            u_div = E[divides].sum() / base
            u_not = E[~divides].sum() / base
            print(f"  P = t-{a}: weighted  P|h: {w_div:+.5f} (claim 0)   P!|h: {w_not:+.5f} (claim {q/(q-1):.4f})"
                  f"   | unweighted (sum E/base)  P|h: {u_div:+.4f}   P!|h: {u_not:+.4f}")
        prof = [E[klin == k].sum() / base for k in range(q + 1)]
        cnt = [int((klin == k).sum()) for k in range(q + 1)]
        profw = [psi2[klin == k].sum() / N - S[klin == k].sum() for k in range(q + 1)]
        print(f"  profile over k_lin = 0..{q}: shifts {cnt}; unweighted sum E/base {[f'{v:+.3f}' for v in prof]};"
              f" weighted (1/N)sum psi_2 - sum S {[f'{v:+.3f}' for v in profw]}")
        print(f"  ({time.time()-t0:.1f} s)")

if __name__ == "__main__":
    main()
