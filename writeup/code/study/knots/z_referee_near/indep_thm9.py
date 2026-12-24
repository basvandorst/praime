# Independent check of Theorem 9 (two-scale relation) with mpmath at 30 digits, own derivation:
#   A(L) = sum_{m in Z} chi_N(m) Phi(m/L) = (L/sqrt N) sum_b chi_N(b) Phihat(L b/N)   (chi_N even primitive, conductor N = p p', Gauss sum sqrt N)
#   H(L) = A(L) - s A(L/2), B(L') = O(L') + s B(2L')  =>  H(L) = (L/(2 sqrt N)) [sum_e s^e O(2^e L) - s O(L/2)].
# Also checks the Mellin factor (1 - s 2^u)/(1 - s 2^{-u-1}) numerically against the direct Mellin transform of the bracket.
import mpmath as mp, random
mp.mp.dps = 30
Phi = lambda x: x ** 4 * mp.e ** (-x * x / 2)
def Phihat(xi):
    z = 2 * mp.pi * xi; return mp.sqrt(2 * mp.pi) * mp.e ** (-z * z / 2) * (z ** 4 - 6 * z * z + 3)
def chi(n, p, pp):
    if n % p == 0 or n % pp == 0: return 0
    return mp.mpf(1) * (1 if pow(n % p, (p - 1) // 2, p) == 1 else -1) * (1 if pow(n % pp, (pp - 1) // 2, pp) == 1 else -1)
def H(N, L, p, pp):
    mmax = int(12 * L) + 1; return 2 * mp.fsum(chi(m, p, pp) * Phi(mp.mpf(m) / L) for m in range(1, mmax, 2))
def O(N, Lp, p, pp):
    bmax = int(12 * N / (2 * mp.pi * Lp)) + 2; return 2 * mp.fsum(chi(b, p, pp) * Phihat(Lp * b / N) for b in range(1, bmax, 2))
def Hpois(N, L, p, pp, s):
    tot = -s * O(N, L / 2, p, pp); e = 0
    while 2 * mp.pi * (2 ** e) * L / N < 12:
        tot += s ** e * O(N, (2 ** e) * L, p, pp); e += 1
    return L / (2 * mp.sqrt(N)) * tot
from sympy import primerange
random.seed(3)
Q = [p for p in primerange(2000, 4000) if p % 4 == 1]
worst = mp.mpf(0)
for _ in range(8):
    p, pp = random.sample(Q, 2); N = p * pp; s = (1 if p % 8 == 1 else -1) * (1 if pp % 8 == 1 else -1)
    for L in (mp.mpf(300), mp.mpf(1200), mp.mpf(5000)):
        hd = H(N, L, p, pp); hp = Hpois(N, L, p, pp, s); worst = max(worst, abs(hd - hp) / max(1, abs(hd)))
        print('p=%d p\'=%d s=%+d L=%s: direct %s poisson %s' % (p, pp, s, mp.nstr(L, 5), mp.nstr(hd, 14), mp.nstr(hp, 14)))
print('worst relative difference', mp.nstr(worst, 3))
# Mellin factor: for a test function O(L') = e^{-L'} the bracket sum_e s^e O(2^e L) - s O(L/2), multiplied by L/2, has Mellin transform
#   (1/2) Gamma(u+1) [sum_e s^e 2^{-e(u+1)} - s 2^{u+1}]  = Gamma(u+1) (1 - s 2^u)/(1 - s 2^{-u-1})   for Re u > -1 (|s 2^{-u-1}| < 1)
for s in (1, -1):
    for u in (mp.mpf('0.3'), mp.mpf('0.5') + 2j, mp.mpf('1.7')):
        f = lambda L: L / 2 * (mp.fsum(s ** e * mp.e ** (-(2 ** e) * L) for e in range(60)) - s * mp.e ** (-L / 2))
        direct = mp.quad(lambda L: f(L) * L ** (u - 1), [0, 1, 10, mp.inf])
        pred = mp.gamma(u + 1) * (1 - s * 2 ** u) / (1 - s * 2 ** (-u - 1))
        print('s=%+d u=%s: direct Mellin %s  formula %s' % (s, mp.nstr(u, 4), mp.nstr(direct, 12), mp.nstr(pred, 12)))
