# Zero-side decomposition per conductor parity at the near-field peak. Gaussian window in log p (sigma 0.1) at xc = sqrt(450000*600000),
# primes p = 1 mod 4 (S) and all primes (A1: conductor k*, A2: conductor -4k*); zeros of both L-functions to height 40 (pari).
import sys, math, time, json, numpy as np, cypari2, gmpy2
from sympy import primerange
SIG = 0.1; xc = math.sqrt(450000.0 * 600000.0); x1, x2 = int(xc * math.exp(-3.5 * SIG)), int(xc * math.exp(3.5 * SIG)) + 1
TH = 40.0; NPER = int(sys.argv[1]); bands = [(0.9, 1.1), (1.2, 2.0)]; NB = [NPER, NPER // 2]
pari = cypari2.Pari(); pari.allocatemem(400_000_000); rng = np.random.default_rng(3)
def w(x): x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); c1 = (primes % 4 == 1)
print('cell [%d,%d) N=%d (N1=%d) sum w^2 all %.1f, p=1(4) %.1f' % (x1, x2, len(primes), c1.sum(), (wp ** 2).sum(), (wp[c1] ** 2).sum()), flush=True)
sq = np.array([p for p in primerange(2, int(math.isqrt(x2)) + 2) if x1 < p * p < x2]); cu = np.array([p for p in primerange(2, 100) if x1 < p ** 3 < x2])
xg = np.linspace(x1, x2, 80001); dx = xg[1] - xg[0]; base = w(xg) / np.log(xg) / np.sqrt(xg); L = np.log(xg)
def Gfun(g): return (base[None, :] * np.exp(1j * np.outer(g, L))).sum(1) * dx
KMAX = int(2.0 * xc) + 1; kall = np.arange(3, KMAX, 2); sf = np.ones(len(kall), bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
kall = kall[sf]
rows = []; t0 = time.time()
for (a, b), nper in zip(bands, NB):
    for cls in (1, 3):
        ks = kall[(kall >= a * xc) & (kall < b * xc) & (kall % 4 == cls)]
        ks = np.sort(rng.choice(ks, nper, replace=False))
        for k in ks:
            k = int(k); kst = k if k % 4 == 1 else -k
            chi = np.array([float(gmpy2.jacobi(kst % int(p), int(p))) for p in primes])
            A1 = float((chi * wp).sum()); A2 = float((chi * wp * np.where(c1, 1.0, -1.0)).sum()); S = float((chi * wp)[c1].sum())
            P = float(((chi != 0) * wp ** 2)[c1].sum()); Pall = float(((chi != 0) * wp ** 2).sum())
            out = dict(k=k, cls=cls, band=[a, b], A1=A1, A2=A2, S=S, P=P, Pall=Pall)
            for tag, D in (('1', kst), ('2', -4 * kst)):
                z = np.array([float(t) for t in pari('lfunzeros(lfuncreate(%d), %f)' % (D, TH))])
                H = 2 * Gfun(z).real
                csq = sum(0.5 * float(w(p * p)) for p in sq if k % int(p))
                ccu = sum((1 / 3) * float(w(p ** 3)) * float(gmpy2.jacobi((D) % int(p), int(p))) for p in cu if k % int(p))
                out['Z' + tag] = float(H.sum()); out['one' + tag] = float((H ** 2).sum()); out['C' + tag] = csq + ccu
                out['nz' + tag] = int(len(z)); out['z1_' + tag] = float(z[0]) if len(z) else None
                out['lo' + tag] = float((H[z < 3]).sum()); out['one_lo' + tag] = float((H[z < 3] ** 2).sum())
            rows.append(out)
        print('band [%.2f,%.2f) class %d: %d moduli done (%.0f s)' % (a, b, cls, nper, time.time() - t0), flush=True)
        json.dump(dict(xc=xc, SIG=SIG, TH=TH, x1=x1, x2=x2, rows=rows), open('zeros_par.json', 'w'))
print('saved', flush=True)
