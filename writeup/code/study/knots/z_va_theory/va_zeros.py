# V_A(r) from the zeros: explicit formula per k, variance split by zero height, USp model.
# Cell of ALL primes in [x1, x2) with a smooth taper; odd squarefree k; chi_k(p) = (p/k) = (k*/p), k* = +-k = 1 mod 4 (conductor k).
import sys, math, time, json, numpy as np, cypari2
from sympy import primerange
SIG = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
x1, x2, T, NPER, SEED = int(27712.8 * math.exp(-3.5 * SIG)), int(27712.8 * math.exp(3.5 * SIG)) + 1, float(sys.argv[3]) if len(sys.argv) > 3 else 40.0, int(sys.argv[1]) if len(sys.argv) > 1 else 300, 1
rng = np.random.default_rng(SEED)
pari = cypari2.Pari(); pari.allocatemem(400_000_000)
xc = 27712.8
def w(x):  # Gaussian window in log x, width SIG, centre xc
    x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); P0 = float((wp ** 2).sum()); N = len(primes)
sq = np.array([p for p in primerange(2, int(math.isqrt(x2)) + 2) if x1 < p * p < x2]); cu = np.array([p for p in primerange(2, 40) if x1 < p ** 3 < x2])
print('cell [%d,%d) N=%d sum w^2=%.1f xc=%.1f squares %s cubes %s' % (x1, x2, N, P0, xc, list(sq), list(cu)), flush=True)
# G(1/2 + i g) = int w(x)/log x x^{-1/2} e^{i g log x} dx on a grid
xg = np.linspace(x1, x2, 60001); dx = xg[1] - xg[0]; base = w(xg) / np.log(xg) / np.sqrt(xg); L = np.log(xg)
def Gfun(g):  # vectorised over array g
    return (base[None, :] * np.exp(1j * np.outer(g, L))).sum(1) * dx
def legendre_table(p):
    t = np.zeros(p, dtype=np.int8); r = (np.arange(1, p) ** 2) % p; t[r] = 1; t[t == 0] = -1; t[0] = 0; return t
tabs = [legendre_table(int(p)) for p in primes]; cutabs = [legendre_table(int(p)) for p in cu]
edges = np.geomspace(0.02, 9.0, 25); bins = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1) if edges[i] >= 0.25]
KMAX = int(9.0 * xc) + 1; kall = np.arange(3, KMAX, 2); sf = np.ones(len(kall), bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
kall = kall[sf]
rows = []; t0 = time.time()
for (a, b) in bins:
    ks = kall[(kall >= a * xc) & (kall < b * xc)]
    if len(ks) > NPER: ks = np.sort(rng.choice(ks, NPER, replace=False))
    for k in ks:
        k = int(k); ks_ = k if k % 4 == 1 else -k
        chi = np.array([tabs[i][ks_ % int(p)] for i, p in enumerate(primes)], float)  # chi_k(p) = (p/k) = (k*/p), k* = +-k = 1 mod 4
        A = float((chi * wp).sum()); P = float(((chi != 0) * wp ** 2).sum())
        z = np.array([float(t) for t in pari('lfunzeros(lfuncreate(%d), %f)' % (ks_, T))])
        G = Gfun(z); Phi = 2 * G.real  # rho and conj(rho)
        csq = sum(0.5 * float(w(p * p)) for p in sq if k % int(p)); ccu = sum((1 / 3) * float(w(p ** 3)) * cutabs[j][ks_ % int(p)] for j, p in enumerate(cu))
        pred = -Phi.sum() - csq - ccu
        parts = [float(-Phi[z < 2].sum()), float(-Phi[(z >= 2) & (z < 6)].sum()), float(-Phi[(z >= 6) & (z < 12)].sum()), float(-Phi[z >= 12].sum())]
        pred20 = -Phi[z < 20].sum() - csq - ccu
        rows.append(dict(k=k, r=k / xc, a=0 if ks_ > 0 else 1, A=A, P=P, pred=pred, pred20=float(pred20), parts=parts, const=float(-csq - ccu), nz=int(len(z)), z1=float(z[0]) if len(z) else None))
    print('bin [%.3f,%.3f) %d k done (%.0f s)' % (a, b, len(ks), time.time() - t0), flush=True)
json.dump(dict(x1=x1, x2=x2, T=T, xc=xc, N=N, P0=P0, rows=rows), open('va_zeros_T%d_n%d_s%.2f.json' % (int(T), NPER, SIG), 'w'))
print('saved', flush=True)
