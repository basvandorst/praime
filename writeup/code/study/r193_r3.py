"""Round 193 (theory): the signed triple singular-series sum R_3(h) = sum over distinct d_1, d_2, d_3 <= h of S_0(D) (Montgomery-
Soundararajan, Kuperberg, de la Breteche), computed exactly from the S_3 table to V, as R_3 = 6 T_3 - 6 (h-2) P_2 + 2h(h-1)(h-2)
with T_3 = sum_{0<u<v<h} (h-v) S({0,u,v}) and P_2 = sum_{d<h} (h-d) S(d); then R_3/(h ln^2 h) and the remainder after de la
Breteche's (9/4) h ln^2 h. usage: python3 r193_r3.py 6000  (about 20 minutes at 6000; 2 minutes at 3000)"""
import numpy as np, math, time, sys
import theory2 as T2
V = int(sys.argv[1]) if len(sys.argv) > 1 else 3000; t0 = time.time()
d = np.arange(1, V); S2 = np.zeros(V); S2[1:] = T2.S_many(np.stack([np.zeros_like(d), d], 1), P=V)
A = np.zeros(V)
for v0 in range(2, V, 100):
    rows = []; idx = []
    for v in range(v0, min(v0 + 100, V)):
        u = np.arange(1, v); rows.append(np.stack([np.zeros_like(u), u, np.full_like(u, v)], 1)); idx.append(np.full(len(u), v))
    rows = np.concatenate(rows); idx = np.concatenate(idx); A += np.bincount(idx, weights=T2.S_many(rows, P=V), minlength=V)
cA = np.cumsum(A); cvA = np.cumsum(np.arange(V) * A); cS = np.cumsum(S2); cdS = np.cumsum(np.arange(V) * S2)
gam = 0.5772156649015329; Acst = 2 - gam - math.log(2 * math.pi)
print('table %d s' % (time.time() - t0))
for h in (100, 300, 500, 1000, 2000, 3000, 4000, 5000, 6000):
    if h > V: break
    T3 = h * cA[h - 1] - cvA[h - 1]; P2 = h * cS[h - 1] - cdS[h - 1]
    R3 = 6 * T3 - 6 * (h - 2) * P2 + 2 * h * (h - 1) * (h - 2); R2 = 2 * P2 - h * (h - 1); L = math.log(h)
    print('h = %5d: R_2 + h ln h - A h = %+8.2f;  R_3 = %14.1f;  R_3/(h ln^2 h) = %.4f;  (R_3 - (9/4) h ln^2 h)/h = %.3f' % (h, R2 + h * L - Acst * h, R3, R3 / (h * L * L), (R3 - 2.25 * h * L * L) / h))
