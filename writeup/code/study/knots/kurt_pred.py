"""Registered prediction of the fourth cumulant of S_k = sum_{p = 1 mod 4, p <= P} (p/k) over odd squarefree k, weight Phi(k/M), M = P^u.
Derivation (heuristic, same principle as KNOTS 9b): E[S^4] splits by the multiset {p1..p4}:
  (pppp): a_p = 1 - rho_p (rho_p = 1/(p+1), fraction of odd squarefree k divisible by p);
  (ppqq), 3 arrangements: a_pq = 1 - rho_p - rho_q + rho_p rho_q;
  (ppqr), 6 arrangements: -(1 - rho_p) t(qr), t = pair deficit (dual squares of qr);
  (pqrs) distinct: -24 sum_{4-sets} (pqrs)^{-1/2} [K(J) - (1/2)(2/pqrs) K(sqrt2 J)], J = sqrt(pqrs/M)   <- the new term Delta4.
kappa4 = m4 - 3 m2^2 with m2 = sum a_p - Delta2.  t(qr) is taken proportional to the kernel pair term, scaled so sum t = Delta2;
Delta2 is printed both from the kernel (prediction) and left as a symbol: the exact run supplies m2, and kappa4_pred is evaluated with the exact Delta2
(the new content is Delta4 and the combinatorics; Delta2 is the already-verified 9b).  Output: all pieces for u in argv."""
import sys, math, numpy as np; from sympy import mobius
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('AMAX = 201')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4}; exec(body, ns)
body2 = src[src.index('AMAX = 201'):src.index('print(\'K1(J) and K(J)')]; exec(body2, ns); K = ns['K']
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1].astype(float); N = len(Q); P = Q[-1]
w = Q**-0.5; rho = 1 / (Q + 1); a = 1 - rho
eps = np.where((Q % 8 == 1) | (Q % 8 == 7), 1.0, -1.0)
print('P = %d, N = %d, sum a_p = %.4f, sum rho_p = %.4f' % (P, N, a.sum(), rho.sum()))
for u in us:
    M = P**u
    # pair kernel terms tau(pq), p != q
    JD = np.sqrt(np.outer(Q, Q) / M); tau = np.outer(w, w) * (K(JD.ravel()).reshape(JD.shape) - 0.5 * np.outer(eps, eps) * K(math.sqrt(2) * JD.ravel()).reshape(JD.shape))
    np.fill_diagonal(tau, 0.0); Tsum = tau.sum()              # = kernel prediction of Delta2 (units: absolute, relative to E[N_k] normalisation of 9b)
    # spectator sum: sum_p (1-rho_p) sum_{q != r, q,r != p} tau(qr) = sum_p (1-rho_p) [Tsum - 2 sum_r tau(pr)]
    spect = (a * (Tsum - 2 * tau.sum(axis=1))).sum() / Tsum     # coefficient multiplying Delta2
    # quadruple term Delta4 = 24 sum_{4-sets} prod w * [K(J) - (1/2)(2/D) K(sqrt2 J)], J = sqrt(D/M)
    D4 = 0.0
    idx = np.arange(N)
    for i in range(N - 3):
        for j in range(i + 1, N - 2):
            kk = idx[j + 1:N - 1]
            # pairs (k, l) with k < l from kk range: build via broadcasting
            Dkl = np.outer(Q[kk], Q) ; mask = np.triu(np.ones((len(kk), N), dtype=bool), k=j + 2)   # l > k
            Dkl = Dkl[mask]; ekl = np.outer(eps[kk], eps)[mask]; wkl = np.outer(w[kk], w)[mask]
            D = Q[i] * Q[j] * Dkl; J = np.sqrt(D / M)
            D4 += (w[i] * w[j] * wkl * (K(J) - 0.5 * eps[i] * eps[j] * ekl * K(math.sqrt(2) * J))).sum()
    D4 *= 24
    App = 3 * (np.outer(a, a) + np.outer(rho, rho) * 0).sum()  # placeholder replaced below
    apq = np.outer(1 - rho, 1 - rho); np.fill_diagonal(apq, 0.0); S_apq = apq.sum()
    print('u = %.2f: Delta2_kernel = %.3f; spectator coefficient c_s = %.4f (kappa4 uses -6 c_s Delta2); Delta4 = %.3f; sum_{p!=q} a_pq = %.3f' % (u, Tsum, spect, D4, S_apq))
    print('   kappa4_pred(Delta2) = [sum a_p + 3 sum a_pq - 6 c_s Delta2 - Delta4] - 3 (sum a_p - Delta2)^2;  with Delta2 = Delta2_kernel: %.2f;  naive (Delta4 = 0): %.2f;  Rademacher -2N = %d'
          % ((a.sum() + 3 * S_apq - 6 * spect * Tsum - D4) - 3 * (a.sum() - Tsum)**2, (a.sum() + 3 * S_apq - 6 * spect * Tsum) - 3 * (a.sum() - Tsum)**2, -2 * N), flush=True)
