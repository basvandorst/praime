"""Gedeelde dichtheidsmodellen voor de verdieping 31V01–V05 (zuivere Python).
Veldcel (a,b): toegestaan als a+b oneven, b ≥ 1, p = a−b ≥ 3, q = a+b, pq ≤ m_N.
HL-model per toegestane cel:  ρ(a,b) = c · C₂·Π_{ℓ|b, ℓ>2}(ℓ−1)/(ℓ−2) · d(p) · d(q),
met d(x) = gladde 3-parameterfit (exp van kwadratische in ln x) op de empirische oneven-priemdichtheid
(fractie priemen onder de oneven getallen in een venster ±50) — dit vervangt 2/ln x, dat voor x < 100 te hoog is;
Hardy–Littlewood 1923: kans dat p en p+2b beide priem zijn ≈ S(2b)/(ln p ln q), S(2b) = 2C₂Π; per oneven cel ×2.
Correctie voor ℓ = p (HL neemt aan dat p de kleine moduli niet deelt): q = p + 2b ≡ 2b (mod p), dus q ≡ 0 als p | b
(cel leeg) en anders factor (p−1)/(p−2); dit is voor p = 3, 5, 7 wezenlijk (rijen van het veld).
Gemiddelde van C₂Π over b is 1, dus c ≈ 1 als het model klopt; c wordt op het hele veld gekalibreerd en gemeld.
Kernelmodel: ρ_k(a,b) = (lijstpunten in box ±h) / (toegestane cellen in box ±h), zonder theorie."""
import math, sys, os
sys.path.insert(0, os.path.dirname(__file__))
import r31_common as C
C2 = 0.6601618158
PUNT = {(r[0], r[1]) for r in C.S}
def Pi(b):
    f = 1.0; n = b
    while n % 2 == 0: n //= 2
    while n > 1:
        p = C.spf[n]; f *= (p - 1) / (p - 2)
        while n % p == 0: n //= p
    return f
def toegestaan(a, b):
    p, q = a - b, a + b
    return b >= 1 and (p & 1) and p >= 3 and p * q <= C.mN
# gladde priemdichtheid d(x) onder de oneven getallen: fit ln d = α0 + α1 L + α2 L², L = ln x, op log-equidistante x ∈ [8, 14000] (venster ±max(50, x/4))
def _dhat(x, W=None):
    if W is None: W = max(50, x // 4)
    lo = max(3, x - W); hi = min(x + W, C.mN); n = k = 0
    for v in range(lo | 1, hi + 1, 2): n += 1; k += v in C.PRS
    return k / n
_xs = sorted({int(round(math.exp(2.1 + 0.03 * i))) for i in range(0, 240) if math.exp(2.1 + 0.03 * i) <= 14000}); _L = [math.log(x) for x in _xs]; _y = [math.log(_dhat(x)) for x in _xs]
def _lsq(L, y):          # kleinste kwadraten voor 3 parameters
    n = len(L); S = [[0.0] * 3 for _ in range(3)]; r = [0.0] * 3
    for l, v in zip(L, y):
        f = (1, l, l * l)
        for i in range(3):
            r[i] += f[i] * v
            for j in range(3): S[i][j] += f[i] * f[j]
    # Gauss-eliminatie
    M = [S[i] + [r[i]] for i in range(3)]
    for i in range(3):
        piv = M[i][i]
        for j in range(i, 4): M[i][j] /= piv
        for k in range(3):
            if k != i:
                f = M[k][i]
                for j in range(i, 4): M[k][j] -= f * M[i][j]
    return [M[i][3] for i in range(3)]
ALPHA = _lsq(_L, _y)
def d(x):
    L = math.log(x); return math.exp(ALPHA[0] + ALPHA[1] * L + ALPHA[2] * L * L)
def rho0(a, b):
    """HL-model zonder kalibratie."""
    if not toegestaan(a, b): return 0.0
    p = a - b
    if b % p == 0: return 0.0                  # q = p + 2b ≡ 0 (mod p): q is dan samengesteld
    return C2 * Pi(b) * (p - 1) / (p - 2) * d(p) * d(a + b)
# kalibratie op het hele veld
_cel = [((p + q) // 2, (q - p) // 2) for p in range(3, C.mN // 5 + 1, 2) for q in range(p + 2, C.mN // p + 1, 2)]
_E = sum(rho0(a, b) for a, b in _cel); CAL_ALLES = len(C.S) / _E
_bulk = [(a, b) for a, b in _cel if a <= 130]; _Eb = sum(rho0(a, b) for a, b in _bulk); _Nb = sum(1 for c in _bulk if c in PUNT)
CAL = _Nb / _Eb                                 # kalibratie op de bulk a ≤ 130 (daar liggen alle schijven/blokken van V01–V05)
def rho(a, b): return CAL * rho0(a, b)
def info():
    return (f'd(x)=exp({ALPHA[0]:.3f}{ALPHA[1]:+.3f}L{ALPHA[2]:+.4f}L²); hele veld {len(_cel)} cellen, ΣHL = {_E:.1f} tegen N = {len(C.S)} (c = {CAL_ALLES:.3f}, '
            f'tekort zit in de rijen p = 3, 5, 7 waar d(p) < 1); bulk a ≤ 130: {len(_bulk)} cellen, ΣHL = {_Eb:.1f} tegen {_Nb}: kalibratie c = {CAL:.3f}')
# kernelmodel (boxkernel) op een raster tot AMAX
AMAX = 300
class Kernel:
    def __init__(s, h=7):
        s.h = h; n = AMAX + 1
        s.P = [[0] * (n + 1) for _ in range(n + 1)]; s.T = [[0] * (n + 1) for _ in range(n + 1)]
        for a in range(n):
            for b in range(n):
                t = 1 if toegestaan(a, b) else 0; k = 1 if (a, b) in PUNT else 0
                s.P[a + 1][b + 1] = s.P[a][b + 1] + s.P[a + 1][b] - s.P[a][b] + k
                s.T[a + 1][b + 1] = s.T[a][b + 1] + s.T[a + 1][b] - s.T[a][b] + t
    def _som(s, M, a0, b0, a1, b1):
        a0 = max(a0, 0); b0 = max(b0, 0); a1 = min(a1, AMAX); b1 = min(b1, AMAX)
        if a1 < a0 or b1 < b0: return 0
        return M[a1 + 1][b1 + 1] - M[a0][b1 + 1] - M[a1 + 1][b0] + M[a0][b0]
    def rho(s, a, b):
        if not toegestaan(a, b): return 0.0
        h = s.h; t = s._som(s.T, a - h, b - h, a + h, b + h)
        return s._som(s.P, a - h, b - h, a + h, b + h) / t if t else 0.0
def schijfcellen(a0, b0, R):
    R2 = R * R; out = []
    for da in range(-int(R), int(R) + 1):
        for db in range(-int(R), int(R) + 1):
            if da * da + db * db <= R2: out.append((a0 + da, b0 + db))
    return out
def in_veld(cel):
    a, b = cel; p, q = a - b, a + b
    return b >= 1 and p >= 3 and p * q <= C.mN
def tel(cellen, dicht):
    n = 0; e = 0.0
    for c in cellen:
        if c in PUNT: n += 1
        e += dicht(*c)
    return n, e
def slope(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
