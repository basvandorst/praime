import numpy as np, subprocess
from lib7z import v_even, v_odd
x = np.linspace(0, 12, 1200001); dx = x[1]-x[0]
ce = float(np.sum(v_even(x)**2)*dx); co = float(np.sum(v_odd(x)**2)*dx)
def thr(v, eps):
    xs = np.linspace(1.5, 4, 25001); a = np.abs(v(xs)); i = np.argmax(a < eps); return xs[i]
te6, to6 = thr(v_even, 1e-6), thr(v_odd, 1e-6); te5, to5 = thr(v_even, 1e-5), thr(v_odd, 1e-5)
date = subprocess.run(['date', '-u'], capture_output=True, text=True).stdout.strip()
txt = f"""REGISTERED PREDICTION, written before any computation on the test range. {date}
Object: T_w(N) = sum over squarefree k of (k/N) w(k/sqrt N), w(x) = sum_m v(m^2 x), with v = v_even(x) = 2e^(-pi x^2)(2 pi x^2 - 1/2) for N = 1 mod 4
and v = v_odd(x) = 2x e^(-pi x^2)(2 pi x^2 - 3/2) for N = 3 mod 4 (odd character: Gamma_R(s+1); derived here, pilot on 9 small N outside the range: identity holds to 1e-15, pilot_odd.log).
Theorem 7Z: T_w(N) = sum over h | N^inf, h > 1 of V_N(sqrt N / h^2), V_N(y) = sum over ALL k of (k/N) v(k/y), V_N(sqrt N) = 0.
Derived facts used: V_N(y) for y = sqrt N/h^2 << 1 is < |v(1/y)| + ..., monotone small; for y >> 1 it is a smooth partial character sum of ~y terms,
random-model RMS sqrt(c y), c = int v^2 = {ce:.5f} (even), {co:.5f} (odd). It depends on N beyond h (through (k/N) for k <= ~2y). It is NOT a function of h alone.
|v_even(x)| < 1e-6 for x > {te6:.3f}, |v_odd(x)| < 1e-6 for x > {to6:.3f}; < 1e-5 for x > {te5:.3f}, {to5:.3f}. With x = h^2/sqrt N: h > {max(te6,to6)**0.5:.3f} N^(1/4) gives < 1e-6.
Test range: all odd squarefree N in [300000, 320000]. h1 = least prime factor. Q = N^(1/4) (23.4 to 23.8).
(A) |T_w(N)| < 1e-6 for every N with h1 > 1.58 Q (and < 1e-5 for every N with h1 > 1.50 Q). Refuted if any such N has |T_w| > 1e-5.
(B1) for N with h1 <= Q/1.5 (h1 <= 13): |T_w(N)| > 0.01 in more than 95 % of cases.
(B2) T_w does not determine h1: for each h1 in {{3,5,7,11,13}} the spread (std over N) of T_w exceeds |mean|, and the conditional distributions overlap (a Bayes classifier of h1 from T_w alone is right in < 50 % of cases over these five classes).
(B3) RMS(T_w | h1) lies within a factor 1.5 of sqrt(c * sqrt(N)/h1^2) for h1 = 3, 5, 7, 11, 13 (c by N mod 4; N ~ 3.1e5).
(B4) transition: for N with y = sqrt N/h1^2 in [0.8, 1.25] (h1 = 23 only in this range), |T_w(N) - v(1/y)| < 0.03 in > 90 % of cases (v by N mod 4).
(C) primes N versus semiprimes N = pq with p, q > 1.58 Q: both |T_w| < 1e-6; ROC AUC of |T_w| for prime-vs-semiprime = 0.5 +- 0.05. ROC AUC of |T_w| for 'h1 <= Q/1.5' versus 'h1 > 1.58 Q' > 0.999.
(D) N = h p' with h in {{7, 11, 13}}, p' prime, y = sqrt N/h^2 on 0.3 .. 10: for y <= 1.25, |T_w - v(1/y)| < 0.03 for > 90 % (universal curve); for y >= 3, std over p' of T_w within a factor 1.5 of sqrt(c y), and std > |mean| (no universal curve).
Honest frame: an exact identity that detects prime factors below ~N^(1/4); not a factoring algorithm (computing T_w costs ~6 sqrt N Jacobi symbols > trial division to N^(1/4)).
"""
open('PREDICTION.txt','w').write(txt); print(txt)
