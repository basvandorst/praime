"""Ronde 31.41: Fourier-spectrum (DFT, eigen radix-2 FFT, lengte 16 384) van de indicator van de lijst tot m_N,
naast het spectrum van de oneven priemen. Pieken bij k = L/ℓ (hoofdbogen van de Hardy–Littlewood-cirkelmethode)."""
import sys, math, cmath, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
L = 16384
def fft(a):
    n = len(a); j = 0
    for i in range(1, n):                                   # bit-omkering
        bit = n >> 1
        while j & bit: j ^= bit; bit >>= 1
        j |= bit
        if i < j: a[i], a[j] = a[j], a[i]
    ln = 2
    while ln <= n:
        w = cmath.exp(-2j * math.pi / ln); h = ln // 2
        wt = [1.0] * h
        for k in range(1, h): wt[k] = wt[k - 1] * w
        for i in range(0, n, ln):
            for k in range(h):
                u = a[i + k]; v = a[i + k + h] * wt[k]; a[i + k] = u + v; a[i + k + h] = u - v
        ln <<= 1
    return a
ind_s = [0j] * L; ind_p = [0j] * L
for r in C.S: ind_s[r[2]] = 1 + 0j
for p in C.PR: ind_p[p] = 1 + 0j
Fs = [abs(z) for z in fft(ind_s)]; Fp = [abs(z) for z in fft(ind_p)]
Ns, Np = len(C.S), len(C.PR)
# eerlijke meting: exacte exponentiële sommen op rationale frequenties 1/ℓ (geen lekkage)
def wsom(lst, l): return abs(sum(cmath.exp(2j * math.pi * n / l) for n in lst)) / len(lst)
mt = {l: (wsom([r[2] for r in C.S], l), wsom(C.PR, l)) for l in (2, 3, 5, 7, 11)}
f0 = {l: sum(1 for r in C.S if r[2] % l == 0) / Ns for l in (3, 5, 7)}
ruis_s = math.sqrt(Ns); ruis_p = math.sqrt(Np)        # verwachte achtergrond |F| voor toevallige fase
achter_s = sorted(Fs[100:8000])[len(Fs[100:8000]) // 2]; achter_p = sorted(Fp[100:8000])[len(Fp[100:8000]) // 2]
print('tijd data+fft', round(time.time() - T0, 2))
print('|W(1/l)|/N lijst,priemen:', {l: (round(a, 4), round(b, 4)) for l, (a, b) in mt.items()})
print('aandeel m=0 mod l in lijst:', {l: round(v, 4) for l, v in f0.items()}, ' voorspeld |W(1/3)|/N = |3f0/2-1/2| =', round(abs(1.5 * f0[3] - .5), 4))
print('mediaan achtergrond |F| lijst', round(achter_s, 2), 'sqrt(N)', round(ruis_s, 2), '; priemen', round(achter_p, 2), round(ruis_p, 2))
pieken = [(l, round(Fs[round(L / l)] / Ns, 4), round(Fp[round(L / l)] / Np, 4)) for l in (2, 3, 4, 5, 6, 7, 8)]
print('FFT-bins k=round(L/l): (l, |F|/N lijst, priemen):', pieken)

BL = (31, 119, 180); RO = (214, 39, 40)
def teken(v, r):
    """x = k (frequentie-bin), y in [0,2]: boven lijst (1..2), onder priemen (0..1), |F|/N op schaal."""
    k0, k1 = int(max(v.x0, 0)), int(min(v.x1, L // 2))
    for yy in (0.0, 1.0, 2.0): v.lijn(v.x0, yy, v.x1, yy, C.RASTER)
    for l in range(2, 60):                                   # rasterlijnen bij k = L/l
        k = L / l
        if v.x0 <= k <= v.x1: v.lijn(k, 0, k, 2, (235, 225, 200) if l > 8 else (220, 200, 160))
    # ruisniveau sqrt(N)/N
    v.lijn(v.x0, 1 + ruis_s / Ns * 1.9 / 0.55, v.x1, 1 + ruis_s / Ns * 1.9 / 0.55, (200, 200, 200))
    v.lijn(v.x0, ruis_p / Np * 1.9 / 0.55, v.x1, ruis_p / Np * 1.9 / 0.55, (200, 200, 200))
    sc = 1.9 / 0.55                                          # |F|/N = 0.55 vult de strook
    for k in range(k0, k1 + 1):
        ys = min(Fs[k] / Ns * sc, 0.98); yp = min(Fp[k] / Np * sc, 0.98)
        if r > 2:  v.lijn(k, 1, k, 1 + ys, BL); v.lijn(k, 0, k, yp, RO)
        else:      v.stip(k, 1 + ys, r, BL); v.stip(k, yp, r, RO)
    if r <= 2:
        for k in range(k0, k1):
            v.lijn(k, 1 + min(Fs[k] / Ns * sc, .98), k + 1, 1 + min(Fs[k + 1] / Ns * sc, .98), BL)
            v.lijn(k, min(Fp[k] / Np * sc, .98), k + 1, min(Fp[k + 1] / Np * sc, .98), RO)
    v.tekst(v.x0 + (v.x1 - v.x0) * 0.01, 1.98, int(v.x0), C.ZWART, 2); v.tekst(v.x1 - (v.x1 - v.x0) * 0.08, 1.98, int(v.x1), C.ZWART, 2)
C.tweeluik('3141_fourier', teken, (0, L // 2, -0.02, 2.02), (1950, 3400, -0.02, 2.02), W=900, H=600, r_uit=0.5, r_in=5)
print('klaar', round(time.time() - T0, 2), 's')
