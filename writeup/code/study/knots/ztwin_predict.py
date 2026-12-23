"""Parameter-free Z translation of the F_q[t] top-step law (each pair of primes contributes -1/sqrt(p p') to the variance,
when the conductor is below the pair's product).  Prediction, no fitted constants:
    1 - g(u) = Phi(u) * (sum_{p <= P, p = 1 mod 4} p^(-1/2))^2 / N,
    Phi(u)   = fraction, in the p^(-1/2) p'^(-1/2) weighting, of pairs with p p' > m  (m = P^u the conductor, sharp cutoff).
Compared against every registered Z measurement of this project (values copied from the KNOTS_23DEC.md logs):
    profile2.log (independent moduli, P = 1e5 set, N = 4800): u = 1.3, 1.6, 1.9, 2.2, 2.4, 3.0
    bigP.log (P = 1.2e6): u = 1.3, 1.6
    square_test.log (P = 2e5): u = 1.8, 1.9, 1.95
The conductor in the runs is m = p1 p2 with p1 ~ P^(u f), f uniform in [0.35, 0.65]; the sharp Phi only needs m ~ P^u.
"""
import math, numpy as np

def primes_1mod4(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[(p % 4 == 1) & (p >= 5)]

def predict(P, us):
    p = primes_1mod4(P).astype(float); N = len(p)
    w = p ** -0.5; W = w.sum(); lp = np.log(p)
    # Phi(u): weighted fraction of ordered pairs (p, p') with ln p + ln p' > u ln P  (weights w w')
    order = np.argsort(lp); lp_s = lp[order]; w_s = w[order]; cw = np.cumsum(w_s)
    out = {}
    for u in us:
        thr = u * math.log(P)
        # for each p, need ln p' > thr - ln p: weight of such p' = W - cw[idx-1]
        idx = np.searchsorted(lp_s, thr - lp_s, side='right')
        tail = W - np.where(idx > 0, cw[np.minimum(idx, N) - 1], 0.0)
        tail[idx >= N] = 0.0
        Phi = float((w_s * tail).sum()) / W**2
        out[u] = (Phi, 1 - Phi * W**2 / N)
    return N, W, out

data = [  # (P, u, g measured, se, source)
    (1e5, 1.3, 0.751, 0.023, 'profile2'), (1e5, 1.6, 0.836, 0.026, 'profile2'), (1e5, 1.9, 0.965, 0.030, 'profile2'),
    (1e5, 2.2, 0.921, 0.028, 'profile2'), (1e5, 2.4, 0.957, 0.030, 'profile2'), (1e5, 3.0, 1.010, 0.031, 'profile2'),
    (1.2e6, 1.3, 0.801, 0.025, 'bigP'), (1.2e6, 1.6, 0.844, 0.027, 'bigP'),
    (2e5, 1.8, 0.9016, 0.0165, 'square_test'), (2e5, 1.9, 0.9283, 0.0167, 'square_test'), (2e5, 1.95, 0.9751, 0.0179, 'square_test')]
if __name__ == '__main__':
    byP = {}
    for P, u, g, se, src in data: byP.setdefault(P, []).append(u)
    pred = {P: predict(int(P), sorted(set(us))) for P, us in byP.items()}
    chi2 = 0; npts = 0
    print('%8s %5s %8s %8s %8s %8s %6s %s' % ('P', 'u', 'Phi', 'g_pred', 'g_meas', 'se', 'z', 'source'))
    for P, u, g, se, src in data:
        N, W, out = pred[P]; Phi, gp = out[u]; z = (g - gp) / se; chi2 += z * z; npts += 1
        print('%8.0f %5.2f %8.3f %8.4f %8.4f %8.4f %+6.2f %s' % (P, u, Phi, gp, g, se, z, src))
    for P in pred:
        N, W, out = pred[P]
        print('P = %.0f: N = %d, (sum p^-1/2)^2 / N = %.4f, times ln P = %.3f  (asymptotic 2/ln P * (1 + 2/ln P)^2 = %.4f)' % (P, N, W * W / N, W * W / N * math.log(P), 2 / math.log(P) * (1 + 2 / math.log(P))**2))
    print('chi2 = %.1f for %d points (no fitted parameters); points beyond 2 se: %d' % (chi2, npts, sum(1 for P, u, g, se, s in data if abs((g - pred[P][2][u][1]) / se) > 2)))
