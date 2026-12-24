# Registered prediction (KNOTS 9o): Gaussian tails of S_k = sum_{all odd p <= P} (p/k) (Jacobi) over odd squarefree k, weight Phi(k/M),
# variance sigma^2 = sum_p a_p - [Delta_A + Delta_B + Delta_cross]  (same-class kernels of 9b for A^2, B^2; mixed kernel of fact 2105 for 2AB).
import sys, math, subprocess, numpy as np
P0 = int(sys.argv[1]); us = sys.argv[2:]
out1 = subprocess.run(['/home/bas/praime/.venv/bin/python3', 'predict_all.py', str(P0)] + us, capture_output=True, text=True).stdout
out2 = subprocess.run(['/home/bas/praime/.venv/bin/python3', 'mixk2.py', str(P0)] + us, capture_output=True, text=True).stdout
print(out1.strip().splitlines()[-len(us) - 2]); 
rows1 = [l.split() for l in out1.strip().splitlines()[-len(us):]]; rows2 = [l.split() for l in out2.strip().splitlines()[-len(us):]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); N = len(Q); P = Q[-1]; sa = (1 - 1 / (Q + 1)).sum()
print('P = %d (all odd primes), N = %d, sum a_p = %.4f' % (P, N, sa))
for u, r1, r2 in zip(us, rows1, rows2):
    dA, dB = float(r1[1]), float(r1[2]); dX = float(r2[2]); sig2 = sa - dA - dB - dX
    print('u = %s: Delta_A = %.2f, Delta_B = %.2f, Delta_cross = %.2f; sigma^2_pred = %.3f; Gaussian fractions |S| > t sigma for t = 2, 2.5, 3: %.5f %.5f %.5f; E|S| = %.3f' % (u, dA, dB, dX, sig2, math.erfc(2 / math.sqrt(2)), math.erfc(2.5 / math.sqrt(2)), math.erfc(3 / math.sqrt(2)), math.sqrt(2 * sig2 / math.pi)), flush=True)
