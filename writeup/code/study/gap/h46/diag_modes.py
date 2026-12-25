"""Which directions carry the non-uniform Fourier modes of (phi, theta_0) at integer radii?
Per direction v (lambda in [0.5, 4] at r ~ R): c_v(k1,k2) = (1/H) sum_r e(k1 phi_r + k2 theta_r),
r = R..R+H-1.  Lists the directions with the largest |c_v| for (1,0), (1,1), (0,1), with
(q, p', t, ||t||, ||t + N/t||, ||N/t||), and the aggregate by classes:
Pythagorean / near-axis (min(|q|,|p'|) <= 3) / generic."""
import sys, math
import numpy as np
from math import gcd

R = int(sys.argv[1]); H = int(sys.argv[2])
T1 = int((0.5*R)**(1/3)); T2 = int((4*R)**(1/3)) + 1
rows = []
for q in range(-T2, T2+1):
    for p in range(-T2, T2+1):
        n = q*q + p*p
        if n < T1*T1 or n > T2*T2 or gcd(abs(q), abs(p)) != 1: continue
        N = (q * pow(p % n, -1, n)) % n
        rows.append((q, p, n, N))
rows = np.array(rows, dtype=np.int64)
q, p, n, N = rows.T
t = np.sqrt(n.astype(float))
lam0 = t**3/R
sel = (lam0 >= 0.5) & (lam0 <= 4.0)
q, p, n, N, t = q[sel], p[sel], n[sel], N[sel], t[sel]
nd = len(t)
rs = np.arange(R, R+H, dtype=np.int64)
modes = {(1,0): np.zeros(nd, complex), (1,1): np.zeros(nd, complex), (0,1): np.zeros(nd, complex),
         (1,-1): np.zeros(nd, complex), (2,1): np.zeros(nd, complex), (1,-2): np.zeros(nd, complex)}
for r in rs:
    G = r*t; m0 = np.floor(G).astype(np.int64); phi = G - m0
    th = ((m0 % n) * N % n) / n
    for (k1, k2), acc in modes.items():
        acc += np.exp(2j*np.pi*(k1*phi + k2*th))
for k in modes: modes[k] /= H
pyth = np.abs(t - np.round(t)) < 1e-9
near = (np.minimum(np.abs(q), np.abs(p)) <= 3) & ~pyth
gen = ~pyth & ~near
print("directions", nd, "pyth", pyth.sum(), "near-axis", near.sum(), "generic", gen.sum())
for k, c in modes.items():
    print("mode", k, "all %.4f" % abs(c.mean()), "| pyth part %.4f" % abs(c[pyth].sum()/nd),
          "near part %.4f" % abs(c[near].sum()/nd), "generic part %.4f" % abs(c[gen].sum()/nd),
          "| mean|c_v| generic %.3f (noise %.3f)" % (np.abs(c[gen]).mean(), 1/math.sqrt(H)))
def nrm(x): return np.abs(x - np.round(x))
for k in [(1,1), (0,1)]:
    c = modes[k]
    idx = np.argsort(-np.abs(c))[:12]
    print("top directions for mode", k)
    for i in idx:
        print("  q=%4d p=%4d t=%7.3f |c|=%.3f ||t||=%.4f ||t+N/t||=%.4f ||N/t||=%.4f lam=%.2f" % (
            q[i], p[i], t[i], abs(c[i]), nrm(t[i]), nrm(t[i] + N[i]/t[i]), nrm(N[i]/t[i]), lam0[sel][i]))
