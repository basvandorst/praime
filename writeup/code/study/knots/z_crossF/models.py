import numpy as np, math, sys
Z = np.load(sys.argv[1]); keys = [tuple(k) for k in Z['keys']]; F = dict(zip(keys, Z['F'])); SE = dict(zip(keys, Z['SE']))
FLOOR = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
AL, AH, DMAX = -12, 20, 12
sel = [(a, b) for (a, b) in keys if AL <= a <= AH and AL <= b <= AH and abs(a - b) <= DMAX]
def se(k): return math.hypot(SE[k], FLOOR)
def chi2(model, subset):
    return sum(((F[k] - model(k)) / se(k)) ** 2 for k in subset), len(subset)
diag = {a: F[(a, a)] for a in range(AL, AH + 1) if (a, a) in F}
def F0(m):  # interpolate diagonal at half-integers
    lo, hi = math.floor(m), math.ceil(m)
    if lo == hi: return diag.get(lo, 0.0)
    return 0.5 * (diag.get(lo, 0.0) + diag.get(hi, 0.0))
off = [k for k in sel if k[0] != k[1]]
print('n off-diagonal cells %d, n diagonal %d' % (len(off), len(sel) - len(off)))
print('M0 F=0 off-diag: chi2 %.0f / %d' % chi2(lambda k: 0.0, off))
print('M1 F=F0(mean):   chi2 %.0f / %d' % chi2(lambda k: F0((k[0] + k[1]) / 2), off))
# M2 separable F0(m) g(d): fit g(d) by least squares per d
g = {}
for d in range(1, DMAX + 1):
    ks = [k for k in off if abs(k[0] - k[1]) == d]
    x = np.array([F0((k[0] + k[1]) / 2) for k in ks]); y = np.array([F[k] for k in ks]); w = np.array([1 / se(k) ** 2 for k in ks])
    g[d] = (w * x * y).sum() / (w * x * x).sum()
print('M2 F=F0(m) g(d): chi2 %.0f / %d ; g(d) = %s' % (*chi2(lambda k: F0((k[0] + k[1]) / 2) * g[abs(k[0] - k[1])], off), {d: round(v, 2) for d, v in g.items()}))
# M3 additive u(a)+u(b), u = F0/2
print('M3 F=u(a)+u(b):  chi2 %.0f / %d' % chi2(lambda k: 0.5 * (diag.get(k[0], 0) + diag.get(k[1], 0)), off))
# M5 min / M6 max
print('M5 F=F0(min):    chi2 %.0f / %d' % chi2(lambda k: diag.get(min(k), 0.0), off))
print('M6 F=F0(max):    chi2 %.0f / %d' % chi2(lambda k: diag.get(max(k), 0.0), off))
# region splits for M0 and M1: k below both primes (max(a,b) < -3), near (|m|<=3), above (min > 3)
for name, sub in [('below both (max<-3)', [k for k in off if max(k) < -3]), ('near (|a+b|<=6)', [k for k in off if abs(k[0] + k[1]) <= 6]), ('above both (min>3)', [k for k in off if min(k) > 3])]:
    print('  region %-22s M0 %.0f/%d  M1 %.0f/%d  M5 %.0f/%d  M6 %.0f/%d' % (name, *chi2(lambda k: 0.0, sub), *chi2(lambda k: F0((k[0] + k[1]) / 2), sub), *chi2(lambda k: diag.get(min(k), 0.0), sub), *chi2(lambda k: diag.get(max(k), 0.0), sub)))
# matrix and SVD on a square block
A = np.arange(AL, AH + 1); Mx = np.array([[F.get((a, b), np.nan) for b in A] for a in A]); Mx = np.nan_to_num(Mx)
U, s, Vt = np.linalg.svd(Mx); print('singular values of F block [%d,%d]: %s' % (AL, AH, np.round(s[:8], 3)))
print('top left singular vector (a index %d..%d):' % (AL, AH)); print(np.round(U[:, 0], 2)); print('top right:'); print(np.round(Vt[0], 2))
# list significant off-diagonal cells (> 4 s.e.)
sig = sorted([(abs(F[k] / se(k)), k, F[k], se(k)) for k in off], reverse=True)[:25]
print('most significant off-diagonal cells (a,b,F,se,sig):')
for s_, k, f, e in sig: print('  a=%3d b=%3d F=%+.3f se=%.3f  %.1f sigma' % (k[0], k[1], f, e, s_))
# marginal: mean F over b for fixed a (off diagonal, |d|<=12) and over d for fixed a?
print('row means over b != a (|d|<=12): a, mean, se_mean')
for a in A:
    ks = [k for k in off if k[0] == a]
    if ks: print('  a=%3d  %+.4f  %.4f (n=%d)' % (a, np.mean([F[k] for k in ks]), np.sqrt(np.mean([se(k)**2 for k in ks]) / len(ks)), len(ks)))
