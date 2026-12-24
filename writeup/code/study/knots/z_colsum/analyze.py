# analyze.py train.npz [profile_out.npz]: column statistics of one cell, reproduction of f, variance-ratio profile V(r), r = k/x_c.
import sys, math, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots'); from kern_m import build
d = np.load(sys.argv[1]); k = d['k'].astype(float); S = d['S'].astype(float); P = d['P'].astype(float); Q = d['Q'].astype(float); M = float(d['M']); a = float(d['a']); b = float(d['b'])
N = len(Q); w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Den = w.sum()
T = S * S - P; A = (w * T).sum() / Den; seA = math.sqrt((w * w * T * T).sum()) / Den
D = np.outer(Q, Q); np.fill_diagonal(D, 0.0); Dm = D[D > 0]; W2 = (Dm ** -0.5).sum()
K = build(4); kern = -(Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum()
print('cell [%g,%g) M=%g N=%d  Den=%.2f W2=%.4f' % (a, b, M, N, Den, W2))
print('exact pair term A = %+.4f (%.4f)   kernel = %+.4f   f = (A - kern)/W2 = %+.4f +- %.4f   [A/W2 = %+.4f, -kern/W2 = %+.4f]' % (A, seA, kern, (A - kern) / W2, seA / W2, A / W2, -kern / W2))
# column z-scores
z = S / np.sqrt(P); print('z = S/sqrt(P): mean %+.4f var %.4f kurt %.4f  P(|z|>2) %.4f (normal .0455)  P(|z|>3) %.5f (normal .0027)  n=%d' % (z.mean(), z.var(), ((z - z.mean()) ** 4).mean() / z.var() ** 2, (abs(z) > 2).mean(), (abs(z) > 3).mean(), len(z)))
hist, edges = np.histogram(z, bins=np.arange(-5, 5.01, 0.5), density=True)
from math import erf
for i in range(len(hist)):
    lo, hi = edges[i], edges[i + 1]; pn = 0.5 * (erf(hi / math.sqrt(2)) - erf(lo / math.sqrt(2))) / 0.5
    print('  z in [%+.1f,%+.1f): %.4f  normal %.4f' % (lo, hi, hist[i], pn))
# profile by k/M and by r = k/x_c
xc = math.sqrt(a * b) * M; r = k / xc
print('\nby k/M: bin, #k, V = mean(S^2-P)/mean(P), s.e., windowed contribution to f (kernel units)')
kb = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2, 2.5, 3, 4, 5, 7.5]
for i in range(len(kb) - 1):
    m = (k / M >= kb[i]) & (k / M < kb[i + 1])
    if m.sum() == 0: continue
    V = T[m].mean() / P[m].mean(); se = T[m].std() / math.sqrt(m.sum()) / P[m].mean()
    print('  [%4.2f,%4.2f) %6d  V=%+.4f +- %.4f   contrib %+.4f' % (kb[i], kb[i + 1], m.sum(), V, se, (w[m] * T[m]).sum() / Den / W2))
rb = np.exp(np.linspace(math.log(0.02), math.log(15), 41)); rb = np.concatenate([[0], rb])
rc = []; Vr = []; Vse = []
print('\nby r = k/x_c, x_c = %.1f: bin, #k, V(r), s.e.' % xc)
for i in range(len(rb) - 1):
    m = (r >= rb[i]) & (r < rb[i + 1])
    if m.sum() < 5: continue
    V = T[m].mean() / P[m].mean(); se = T[m].std() / math.sqrt(m.sum()) / P[m].mean()
    rc.append(math.sqrt(max(rb[i], 0.01) * rb[i + 1])); Vr.append(V); Vse.append(se)
    print('  r in [%6.3f,%6.3f) %6d  V=%+.4f +- %.4f' % (rb[i], rb[i + 1], m.sum(), V, se))
if len(sys.argv) > 2: np.savez(sys.argv[2], rc=np.array(rc), V=np.array(Vr), se=np.array(Vse), rb=rb)
