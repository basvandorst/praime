# Full machinery:  E[(D/k) | k = c mod 4] = -(K_even + s_c K_odd)/sqrt(D), s_1 = +1, s_3 = -1, with
#   D = 1 mod 4: K_even = K_same, K_odd = K_odd4 := K_odd(2J) - K_odd(J);   D = 3 mod 4: K_even = K_mix, K_odd = K_odd;
#   a small prime p0 | D: all kernels with the p0 correction (kern_p0).
# (1) DeltaVar_{p0}(c) = -2 sum_{p != p' != p0} [K_even + s_c K_odd](J') / sqrt(p p' p0)  at P = 1999, u = 1.6  vs exact (cellvar_exact_P2000.log, X = 2000).
# (2) Per-class variance of the all-primes family with the same-type class split included: P, u from argv (registered prediction when run before the exact).
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0
K = build(4); KP = {p0: build_p0(4, p0) for p0 in (3, 5, 7, 11)}
def kern(KK, D, J, sc):
    same = (np.mod(D, 4) == 1)
    ke = np.where(same, KK['Ks'](J), KK['Km'](J)); ko = np.where(same, KK['Ko'](2 * J) - KK['Ko'](J), KK['Ko'](J))
    return ke + sc * ko
def primes_upto(P0):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; return Q[Q >= 3].astype(float)
# (1)
Q = primes_upto(2000); P = Q[-1]; M = P ** 1.6
print('(1) P = %d u = 1.6: DeltaVar_p0 full machinery vs exact' % P)
ex = {3: (-37.1, -52.3), 5: (-40.5, -55.4), 7: (-43.6, -54.5), 11: (-41.6, -50.8)}
for p0 in (3, 5, 7, 11):
    Qr = Q[Q != p0]; D = np.outer(Qr, Qr) * p0; np.fill_diagonal(D, 0.0); mask = D > 0; Dm = D[mask]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5
    out = [-2 * (wgt * kern(KP[p0], Dm, J, sc)).sum() for sc in (1.0, -1.0)]
    print('   p0 = %2d: predicted class 1 %+.1f (exact %+.1f), class 3 %+.1f (exact %+.1f)' % (p0, out[0], ex[p0][0], out[1], ex[p0][1]), flush=True)
# (2)
for arg in sys.argv[1:]:
    P0, u = arg.split(':'); Q = primes_upto(int(P0)); P = Q[-1]; M = P ** float(u); sa = (1 - 1 / (Q + 1)).sum(); N = len(Q)
    D = np.outer(Q, Q); np.fill_diagonal(D, 0.0); mask = D > 0; Dm = D[mask]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5
    # S = A + eps_c B; E[S^2 | c] = sum a_p + sum_{p != p'} eps-factors E[(pp'/k)|c]: for same-type pairs the symbol (p/k)(p'/k) = (pp'/k) directly; mixed pairs (p/k)(q/k) = (pq/k) too.
    # S_k = sum_p (p/k) exactly, so E[S^2|c] = sum_p E[(p/k)^2] + sum_{p != p'} E[(pp'/k)|c] = sa - sum_{p != p'} [K_even + s_c K_odd](J)/sqrt(pp')
    for c, sc in ((1, 1.0), (3, -1.0)):
        same = (np.mod(Dm, 4) == 1); ke = np.where(same, K['Ks'](J), K['Km'](J)); ko = np.where(same, K['Ko'](2 * J) - K['Ko'](J), K['Ko'](J))
        tot_e = (wgt * ke).sum(); tot_o = (wgt * sc * ko).sum(); same_o = (wgt[same] * sc * ko[same]).sum()
        print('(2) P = %d u = %s class %d: Var pred = %.2f  (sum a_p %.2f, even part %.2f, odd part %.2f of which same-type new term %.2f)' % (P, u, c, sa - tot_e - tot_o, sa, tot_e, tot_o, same_o), flush=True)
