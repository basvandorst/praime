# Prediction of the mixed cumulants kappa31 = E[A^3 B] - 3 E[A^2] E[AB] and kappa13 per class k mod 4 from quadruple dual squares:
# kappa31(class c) = 2 C_c - 6 sum_{p1<p2<p3 in class 1} sum_{q in class 3} D^{-1/2} [K_mix(J) + s_c K_odd(J)],  D = p1 p2 p3 q, J = sqrt(D/M), s_1 = +1, s_3 = -1,
# kappa13 analog with one p and three q's (D = p q1 q2 q3 = 3 mod 4 as well).  C_c = -E[AB]_c (from data: 25.52 / 1.05).
import sys, math, numpy as np, itertools
exec(open('oddkernel.py').read().split("P0 = int(sys.argv[1])")[0].replace("print(", "(lambda *a, **k: None)("))
P0 = int(sys.argv[1]); u = float(sys.argv[2])
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; M = P**u
Q1 = Q[Q % 4 == 1]; Q3 = Q[Q % 4 == 3]
JG = np.exp(np.linspace(math.log(1e-3), math.log(400), 1200)); KmG = K_mix(JG); KoG = K_odd(JG)
def Km(J): return np.interp(np.log(J), np.log(JG), KmG, left=0.0, right=0.0)
def Ko(J): return np.interp(np.log(J), np.log(JG), KoG, left=0.0, right=0.0)
def quad_sum(T, S):   # sum over 3-sets of T and singles of S of D^-1/2 [Km, Ko]
    sm = np.zeros(2); T = np.sort(T); n = len(T)
    for i in range(n - 2):
        for j in range(i + 1, n - 1):
            D = T[i] * T[j] * np.outer(T[j + 1:], S); J = np.sqrt(D / M); r = D ** -0.5
            sm += [(r * Km(J.ravel()).reshape(J.shape)).sum(), (r * Ko(J.ravel()).reshape(J.shape)).sum()]
    return sm
q31 = quad_sum(Q1, Q3); q13 = quad_sum(Q3, Q1)
print('P = %d, u = %.2f: sum_{3-sets x single} D^-1/2 K_mix, K_odd:  (p p p q): %.3f, %.3f;  (p q q q): %.3f, %.3f' % (P, u, *q31, *q13))
for c, sgn, C in ((1, 1, 25.52), (3, -1, 1.05)):
    k31 = 2 * C - 6 * (q31[0] + sgn * q31[1]); k13 = 2 * C - 6 * (q13[0] + sgn * q13[1])
    print('class k = %d mod 4: kappa31_pred = %.1f, kappa13_pred = %.1f   (data at P = 1999, u = 1.6: class 1: 2128, 2416; class 3: 201, 430)' % (c, k31, k13), flush=True)
