#!/usr/bin/env python3
"""h236: the two-dimensional Hessian of the Theorem N phase, in both coordinate systems.

Phase (square-root part, section 250, at fixed u = sqrt(Y)):  F = 2 u sqrt(L),  L = n + j/k.
(a) idea 9's own coordinates (n, v), v = j/k  -- "the directions (n, 1/k)".
(b) the surviving frame (n, k) at fixed j.
Also the full invariant of 252 Lemma 5, F - j*xmid/k, with xmid treated as the smooth value u/sqrt(L).
"""
import sympy as sp

u, n, v, k, j, L = sp.symbols('u n v k j L', positive=True)

print("== (a) idea 9's coordinates (n, v), v = j/k ==")
Fa = 2 * u * sp.sqrt(n + v)
Ha = sp.hessian(Fa, (n, v))
print("Hessian =", sp.simplify(Ha))
print("det =", sp.simplify(Ha.det()), "   rank =", Ha.rank())

print("\n== (b) (n, k) at fixed j ==")
Fb = 2 * u * sp.sqrt(n + j / k)
Hb = sp.hessian(Fb, (n, k))
detb = sp.simplify(Hb.det())
print("F_n  =", sp.simplify(sp.diff(Fb, n)))
print("F_k  =", sp.simplify(sp.diff(Fb, k)))
print("F_kk =", sp.simplify(sp.diff(Fb, k, 2)))
print("det  =", sp.factor(detb))
claim = -u**2 * j / (k**3 * (n + j/k)**2)
print("det - (-u^2 j/(k^3 L^2)) =", sp.simplify(detb - claim))

print("\n== (c) with the Lemma 5 twist, xmid -> u/sqrt(L) (smooth surrogate) ==")
Fc = 2 * u * sp.sqrt(n + j / k) - j * (u / sp.sqrt(n + j / k)) / k
Hc = sp.hessian(Fc, (n, k))
print("det =", sp.factor(sp.simplify(Hc.det())))

print("\n== (d) 1-d derivatives in k at fixed (j, n), the only long direction ==")
F1 = 2 * u * sp.sqrt(n + j / k)
d1 = sp.simplify(sp.diff(F1, k)); d2 = sp.simplify(sp.diff(F1, k, 2))
print("F'  =", sp.factor(d1))
print("F'' =", sp.factor(d2))
print("F'' - [2uj/(k^3 sqrt L) - u j^2/(2 k^4 L^(3/2))] =",
      sp.simplify(d2 - (2*u*j/(k**3*sp.sqrt(n+j/k)) - u*j**2/(2*k**4*(n+j/k)**sp.Rational(3,2)))))
