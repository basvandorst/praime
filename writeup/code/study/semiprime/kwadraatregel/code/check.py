#!/usr/bin/env python3
"""Controle van de regels voor 225->4, 441->5, 1521->8, 4225->9, 8281->10.
Nieuwe, zelfstandige analyse (6 dec 2026)."""
from fractions import Fraction as F
import itertools, math, sys

PAREN = [(225, 4), (441, 5), (1521, 8), (4225, 9), (8281, 10)]

def is_sq(x):
    return x >= 0 and math.isqrt(x) ** 2 == x

def regel_A(n):
    """f = (p+q)/2 met sqrt(n) = p*q (p<=q)."""
    m = math.isqrt(n)
    assert m * m == n
    for p in range(2, math.isqrt(m) + 1):
        if m % p == 0:
            return (p + m // p) // 2
    return None

def regel_B(n):
    """f = kleinste k > n^(1/4) met k^2 - sqrt(n) een kwadraat (zonder priemfactoren)."""
    m = math.isqrt(n)
    k = math.isqrt(m) + 1
    while not is_sq(k * k - m):
        k += 1
    return k

def regel_C(n):
    """Rechtstreeks in n: kleinste a > sqrt(n) met a^2 - n kwadraat EN (a+sqrt n)/2, (a-sqrt n)/2 beide kwadraten.
    Dan is a = (p^2+q^2)/2 en f = sqrt((a+sqrt n)/2)."""
    m = math.isqrt(n)
    a = m + 1
    while True:
        if is_sq(a * a - n) and (a + m) % 2 == 0 and is_sq((a + m) // 2) and is_sq((a - m) // 2):
            return math.isqrt((a + m) // 2), a
        a += 1

def regel_C_eerste(n):
    """Alleen de eerste Fermat-treffer op n zelf (zonder extra eis) — ter vergelijking."""
    m = math.isqrt(n)
    a = m + 1
    while not is_sq(a * a - n):
        a += 1
    return a

def lagrange(xs, ys):
    k = len(xs); coef = [F(0)] * k
    for i in range(k):
        basis = [F(1)]; denom = F(1)
        for j in range(k):
            if j == i: continue
            denom *= (xs[i] - xs[j])
            nb = [F(0)] * (len(basis) + 1)
            for t, c in enumerate(basis):
                nb[t] += -xs[j] * c; nb[t + 1] += c
            basis = nb
        for t in range(k): coef[t] += ys[i] * basis[t] / denom
    return coef

def ev(coef, x): return sum(c * F(x) ** t for t, c in enumerate(coef))

def main():
    print("== De vijf paren ==")
    print(f"{'n':>6} {'sqrt n':>6} {'f':>3} {'f^2-sqrt n':>10} {'A':>3} {'B':>3} {'C':>3} {'a(C)':>5} {'1e Fermat-a':>11} {'ceil n^1/4':>10}")
    ok = {"A": 0, "B": 0, "C": 0, "ceil": 0}
    for n, f in PAREN:
        m = math.isqrt(n); fa = regel_A(n); fb = regel_B(n); fc, a = regel_C(n)
        c4 = math.ceil(n ** 0.25 - 1e-9)
        ok["A"] += fa == f; ok["B"] += fb == f; ok["C"] += fc == f; ok["ceil"] += c4 == f
        print(f"{n:>6} {m:>6} {f:>3} {f*f-m:>10} {fa:>3} {fb:>3} {fc:>3} {a:>5} {regel_C_eerste(n):>11} {c4:>10}")
    print("treffers op 5:", ok)

    print("\n== Controleset: alle (p*q)^2 met p<q priem < 50 ==")
    primes = [p for p in range(3, 50) if all(p % d for d in range(2, int(p ** .5) + 1))]
    tot = goed = {"A": 0, "B": 0, "C": 0, "ceil": 0}; tot = 0
    worst = None
    for p, q in itertools.combinations(primes, 2):
        n = (p * q) ** 2; f = (p + q) // 2; tot += 1
        fa = regel_A(n); fb = regel_B(n); fc, a = regel_C(n)
        c4 = math.ceil(n ** 0.25 - 1e-9)
        goed["A"] += fa == f; goed["B"] += fb == f; goed["C"] += fc == f; goed["ceil"] += c4 == f
        if a != (p * p + q * q) // 2:
            print("  afwijking a:", n, a, (p * p + q * q) // 2)
        d = regel_C_eerste(n) - a
        if worst is None or d < worst[0]: worst = (d, n, regel_C_eerste(n), a)
    print(f"aantal n: {tot}; goed:", goed)
    print("regel C: a is altijd (p^2+q^2)/2; eerste Fermat-treffer op n ligt vaak eerder (bv. n=%d: eerste a=%d, juiste a=%d)" % worst[1:])

    print("\n== Polynoom ==")
    X = [n for n, _ in PAREN]; Y = [f for _, f in PAREN]; M = [math.isqrt(n) for n in X]
    print("graad 3, leave-one-out (4 punten fitten, 5e voorspellen):")
    for pts in itertools.combinations(range(5), 4):
        r = [i for i in range(5) if i not in pts][0]
        c = lagrange([X[i] for i in pts], [Y[i] for i in pts])
        print(f"  zonder n={X[r]:>5}: voorspelt {float(ev(c, X[r])):8.3f}, gewenst {Y[r]}")
    c = lagrange(X, Y)
    print("graad 4 in n (Lagrange, past per constructie):")
    for t, ct in enumerate(c): print(f"  n^{t}: {ct}")
    c = lagrange(M, Y)
    print("graad 4 in m = sqrt(n):")
    for t, ct in enumerate(c): print(f"  m^{t}: {ct}")
    print("controle graad-4 op de 5 punten:", [int(ev(c, m)) for m in M])
    print("voorspelling graad-4 (in m) voor 55^2=3025 en 57^2=3249:", float(ev(c, 55)), float(ev(c, 57)),
          " echte regel geeft:", regel_B(3025), regel_B(3249))

if __name__ == "__main__":
    main()
