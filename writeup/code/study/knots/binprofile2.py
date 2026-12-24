# Profile of the pair term by modulus bin, sieved family: odd squarefree b > 1 with a narrow Gaussian window phi(b/B), B = P^y.
#   Exact(B) = sum_{p != p'} E_b[(pp'/b)] = E_b[Shat^2 - P1];  Pred(B) = -sum_{p != p'} (pp')^{-1/2} K_bin(sqrt(pp'/B)),
#   K_bin(J) = 1 - (sum_{n in Z} g(n^2/J^2) - J int g(t^2) dt)/g(0), g = Fourier transform of the window (the K1s formula with the bin window).
import sys, math, numpy as np; from sympy import primerange; from scipy.integrate import quad
P0 = int(sys.argv[1]); w = float(sys.argv[2]); ys = [float(x) for x in sys.argv[3:]]
Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = max(primerange(3, P0 + 1)); N = len(Q)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
I, Jx = np.triu_indices(N, 1); D = Q[I].astype(float) * Q[Jx]; W2 = (Q ** -0.5).sum() ** 2 - (1 / Q).sum()
phi = lambda x: np.exp(-(x - 1) ** 2 / (2 * w * w))
g = lambda xi: w * math.sqrt(2 * np.pi) * np.exp(-2 * np.pi ** 2 * w * w * xi * xi) * np.cos(2 * np.pi * xi)
G0 = quad(lambda t: g(t * t), -np.inf, np.inf, limit=400)[0]
from sympy import mobius
MU = [(a, int(mobius(a))) for a in range(1, 202, 2) if mobius(a) != 0]
def K1bin(j):
    n = np.arange(-int(4 * j) - 5, int(4 * j) + 6); return 1 - (g(n * n / (j * j)).sum() - j * G0) / g(0)
JG = np.exp(np.linspace(math.log(1e-3), math.log(400), 800)); KG = np.zeros_like(JG)
for a, mu in MU: KG += mu / a ** 2 * np.array([K1bin(a * j) for j in JG])
KG *= math.pi ** 2 / 8
Kbin = lambda J: np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), KG, left=KG[0], right=KG[-1])
# sanity: the same formula with the Phi_4 window reproduces the registered K_same
from kern_m import build
Fh = lambda xi: math.sqrt(2 * np.pi) * ((2 * np.pi * xi) ** 4 - 6 * (2 * np.pi * xi) ** 2 + 3) * np.exp(-(2 * np.pi * xi) ** 2 / 2)
F0h = quad(lambda t: Fh(t * t), -np.inf, np.inf)[0]
def K14(j):
    n = np.arange(-int(6 * j) - 5, int(6 * j) + 6); return 1 - (Fh(n * n / (j * j)).sum() - j * F0h) / Fh(0)
def K4(J): return (math.pi ** 2 / 8) * sum(mu / a ** 2 * np.array([K14(a * j) for j in J]) for a, mu in MU)
Jt = np.array([0.3, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]); print('sanity K_same: formula', np.round(K4(Jt), 4), ' registered', np.round(build(4)['Ks'](Jt), 4))
print('P = %d N = %d W^2 = %.3f w = %.2f   K_bin at J = 0.3,0.7,1,1.5,2,3,5: %s' % (P, N, W2, w, np.round(Kbin(Jt), 3)))
for y in ys:
    B = P ** y; hi = int(B * (1 + 6 * w)) + 2; b = np.arange(3, hi, 2); sf = np.ones(len(b), dtype=bool)
    for d in range(3, int(math.isqrt(hi)) + 1, 2): sf[(((-3) % (d * d)) // 2 + ((d*d - 3) % 2 == 0) * 0)::0 or 1] = sf[(((-3) % (d * d)) // 2 + ((d*d - 3) % 2 == 0) * 0)::0 or 1]  # placeholder, replaced below
    sf = np.ones(len(b), dtype=bool)
    for d in range(3, int(math.isqrt(hi)) + 1, 2):
        m = d * d; first = ((m - 3) % (2 * m) + 3) % (2 * m)  # smallest odd multiple of m that is >= 3 is m itself (m odd)
        sf[(m - 3) // 2::m] = False
    b = b[sf]; wb = phi(b / B); S = np.zeros(len(b)); P1 = np.zeros(len(b))
    for p in Q: v = tabs[int(p)][b % p].astype(float); S += v; P1 += (v != 0)
    Den = wb.sum(); exact = (wb * (S * S - P1)).sum() / Den; S2 = (wb * S * S).sum() / Den; P1m = (wb * P1).sum() / Den
    pred = -(D ** -0.5 * Kbin(np.sqrt(D / B))).sum()
    print('y = %.2f B = %9.0f #b = %6d  mean S^2 = %8.2f mean P1 = %7.2f  exact = %+8.3f  pred = %+8.3f  rem = %+8.3f  [/W^2: exact %+.3f pred %+.3f rem %+.3f]' % (y, B, len(b), S2, P1m, exact, pred, exact - pred, exact / W2, pred / W2, (exact - pred) / W2), flush=True)
