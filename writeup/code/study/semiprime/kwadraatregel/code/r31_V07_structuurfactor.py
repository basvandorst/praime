"""31V07: 2D-structuurfactor S(k) van het (a,b)-veld op een 256×256-bezettingsrooster (a, b ∈ [0,256), hoorn-masker, a+b oneven),
eigen radix-2-FFT (rij/kolom). Omdat masker en dichtheidsgradiënt zelf een spectrum geven, wordt de verwachte amplitude afgetrokken:
S_rel(k) = |F_echt(k) − F_ρ(k)|² / Σ ρ_c(1−ρ_c)  met ρ_c de lokale dichtheid (venster 21×21 uit de data zelf, of het HL-model van 31-46).
Voor een Bernoulli-bezetting van hetzelfde masker met dezelfde ρ is dat vlak 1 (Poisson-niveau). Torquato–Stillinger 2003: hyperuniform
als S(k→0) → 0. Pieken op restklassen: k = (N/3)(1,∓1) (p resp. q mod 3), (N/5)(1,∓1), (N/7)(1,∓1)."""
import sys, math, time, cmath
sys.path.insert(0, 'code')
import r31_common as C, r31_V_common as V
from r31_paneel import Paneel
T0 = time.time(); N = 256; W = 10
def fft1(x):
    n = len(x); j = 0; x = x[:]
    for i in range(1, n):                                    # bitomkering
        bit = n >> 1
        while j & bit: j ^= bit; bit >>= 1
        j |= bit
        if i < j: x[i], x[j] = x[j], x[i]
    l = 2
    while l <= n:
        wl = cmath.exp(-2j * math.pi / l); h = l // 2
        tw = [1.0] * h
        for t in range(1, h): tw[t] = tw[t - 1] * wl
        for s in range(0, n, l):
            for t in range(h):
                u = x[s + t]; v = x[s + t + h] * tw[t]; x[s + t] = u + v; x[s + t + h] = u - v
        l *= 2
    return x
def fft2(g):
    """g: lijst van N rijen (index a) van N waarden (index b) → F[ka][kb]."""
    R = [fft1([complex(v) for v in rij]) for rij in g]
    kol = [fft1([R[a][b] for a in range(N)]) for b in range(N)]
    return [[kol[b][a] for b in range(N)] for a in range(N)]
def raster(d):
    g = [[0.0] * N for _ in range(N)]
    for (a, b), v in d.items():
        if a < N and b < N: g[a][b] = v
    return g
punt = {c: 1.0 for c in V.PUNT if c[0] < N}
rho = V.dichtheidskaart(V.PUNT, N - 1, W)                        # lokale dichtheid uit de data (venster 21×21)
# HL-modeldichtheid (31-46): per veldcel c·2·S_HL(2b)/(ln p ln q), gekalibreerd op het aantal punten in het venster
C2 = 0.6601618158
def hl(b):
    f = 2 * C2; n = b
    while n % 2 == 0: n //= 2
    while n > 1:
        p = C.spf[n]; f *= (p - 1) / (p - 2)
        while n % p == 0: n //= p
    return f
rho_hl = {(a, b): 2 * hl(b) / (math.log(a - b) * math.log(a + b)) for (a, b) in rho}
f = len(punt) / sum(rho_hl.values()); rho_hl = {c: min(1.0, f * v) for c, v in rho_hl.items()}
print(f'venster {N}×{N}: {len(rho)} veldcellen, {len(punt)} punten; HL-kalibratie c = {f:.3f}')
def S_rel(bezet, dichth):
    Fb = fft2(raster(bezet)); Fr = fft2(raster(dichth)); norm = sum(r * (1 - r) for r in dichth.values())
    return [[abs(Fb[i][j] - Fr[i][j]) ** 2 / norm for j in range(N)] for i in range(N)]
S_data = S_rel(punt, rho); S_hl = S_rel(punt, rho_hl)
nul = []
for z in range(6):                                            # nulmodel: Bernoulli met ρ; dichtheid daarna opnieuw uit de realisatie geschat (zelfde procedure)
    P0 = V.bernoulli_nul(rho, 707 + z, len(punt)); P0 = {c for c in P0 if c[0] < N}
    nul.append(S_rel({c: 1.0 for c in P0}, V.dichtheidskaart(P0, N - 1, W)))
rho5 = V.dichtheidskaart(V.PUNT, N - 1, W, masker=V.toegestaan); nul5 = []
for z in range(6):                                            # strenger nulmodel: Bernoulli op de cellen toegestaan mod 2·3·5
    P0 = V.bernoulli_nul(rho5, 807 + z, len(punt)); P0 = {c for c in P0 if c[0] < N}
    nul5.append(S_rel({c: 1.0 for c in P0}, V.dichtheidskaart(P0, N - 1, W, masker=V.toegestaan)))
S_data5 = S_rel(punt, rho5)                                    # data met de mod-2·3·5-dichtheid afgetrokken (zelfde procedure als nul235)
print(f'FFT\'s klaar na {time.time() - T0:.1f} s')
def kf(i): return i if i <= N // 2 else i - N                  # frequentie-index −128…127
def schil(S, r0, r1):
    v = [S[i][j] for i in range(N) for j in range(N) if r0 <= math.hypot(kf(i), kf(j)) < r1]
    return sum(v) / len(v)
def piek(S, ka, kb):
    """Maximum in een 3×3-omgeving rond de dichtstbijzijnde bin van (ka, kb)."""
    i0, j0 = round(ka) % N, round(kb) % N
    return max(S[(i0 + di) % N][(j0 + dj) % N] for di in (-1, 0, 1) for dj in (-1, 0, 1))
def med(S):
    v = sorted(S[i][j] for i in range(0, N, 3) for j in range(0, N, 3)); return v[len(v) // 2]
def richting(S, r0=10, r1=120, br=2.5):
    """Gemiddelde en mediaan van S op bins binnen br van de lijn kb = −ka (p-richting), kb = ka (q-richting), de assen, en de rest."""
    groep = {'p-diag': [], 'q-diag': [], 'assen': [], 'rest': []}
    for i in range(N):
        for j in range(N):
            x, y = kf(i), kf(j); r = math.hypot(x, y)
            if not (r0 <= r < r1): continue
            dp = abs(x + y) / math.sqrt(2); dq = abs(x - y) / math.sqrt(2)
            g = 'p-diag' if dp <= br else 'q-diag' if dq <= br else 'assen' if min(abs(x), abs(y)) <= br else 'rest'
            groep[g].append(S[i][j])
    return {g: (sum(v) / len(v), sorted(v)[len(v) // 2]) for g, v in groep.items()}
rd = richting(S_data); rn = richting(nul[0]); rd5 = richting(S_data5); r5 = richting(nul5[0])
print('richting (10 ≤ |k| < 120): gemiddelde / mediaan van S_rel   data | nul  ||  data235 | nul235')
for g in ('p-diag', 'q-diag', 'assen', 'rest'):
    print(f'  {g:7s}  {rd[g][0]:6.2f} / {rd[g][1]:5.2f} | {rn[g][0]:5.2f} / {rn[g][1]:5.2f}  ||  {rd5[g][0]:6.2f} / {rd5[g][1]:5.2f} | {r5[g][0]:5.2f} / {r5[g][1]:5.2f}')
print('schil |k| (bins van 2π/256 per cel)   S_data   S_HL   nul (gem ± spreiding over 6)   | mod-2·3·5-masker')
schillen = [(1, 3), (3, 6), (6, 10), (10, 14), (14, 20), (20, 30), (30, 50), (50, 80), (80, 128)]
prof = []
for r0, r1 in schillen:
    sd, sh = schil(S_data, r0, r1), schil(S_hl, r0, r1); sn = [schil(Sz, r0, r1) for Sz in nul]
    m = sum(sn) / len(sn); sdv = math.sqrt(sum((x - m) ** 2 for x in sn) / (len(sn) - 1))
    s5 = sum(schil(Sz, r0, r1) for Sz in nul5) / 6; d5 = schil(S_data5, r0, r1)
    prof.append((r0, r1, sd, sh, m, sdv, s5))
    print(f'  [{r0:3d},{r1:3d})  golflengte {N / r1:5.1f}–{N / r0:5.1f} cellen   {sd:6.3f}  {sh:6.3f}   {m:6.3f} ± {sdv:.3f}   data235 {d5:6.3f} nul235 {s5:6.3f}')
print(f'mediaan van de kaart: data {med(S_data):.3f}, HL {med(S_hl):.3f}, nul {sum(med(Sz) for Sz in nul) / 6:.3f}, nul235 {sum(med(Sz) for Sz in nul5) / 6:.3f} (exponentieel: ln 2 = 0,693)')
print('restklasse-pieken (3×3-max, S_data / S_nul-gemiddelde):')
pieken = {}
for naam, l in (('3', 3), ('5', 5), ('7', 7), ('11', 11)):
    for teken, lab in ((-1, 'p'), (1, 'q')):                  # a−b ≡ 0 mod l ↔ k ∝ (1,−1); a+b ↔ (1,1)
        ka, kb = N / l, teken * N / l
        pd = piek(S_data, ka, kb); pn = sum(piek(Sz, ka, kb) for Sz in nul) / 6; p5 = sum(piek(Sz, ka, kb) for Sz in nul5) / 6; pd5 = piek(S_data5, ka, kb); pieken[(l, lab)] = (pd, pn)
        print(f'  mod {naam} ({lab}): k = ({ka:.1f},{kb:.1f})  data {pd:7.2f}  nul {pn:5.2f}  |  data235 {pd5:7.2f}  nul235 {p5:6.2f}')
pd = piek(S_data, N / 2, N / 2); pn = sum(piek(Sz, N / 2, N / 2) for Sz in nul) / 6
print(f'  pariteit (N/2,N/2): data {pd:.2f}, nul {pn:.2f} (zit in het masker; afgetrokken)')
# ---------- beelden ----------
def kl(s):                                                    # log-kleurschaal: blauw 0,03 … wit 1 … rood 30
    return V.kleurschaal(0.5 + 0.5 * math.log10(max(s, 1e-6)) / 1.5)
def kaart(img, X0, Y0, pix, S, half):
    """Gecentreerde kaart van S voor |ka|, |kb| ≤ half; pix pixels per bin."""
    for i in range(-half, half):
        for j in range(-half, half):
            img.rect(X0 + (i + half) * pix, Y0 + (half - 1 - j) * pix, X0 + (i + half + 1) * pix, Y0 + (half - j) * pix, kl(S[i % N][j % N]))
def uit():
    img = C.Img(900, 960, C.WIT); pix = 3; half = 128
    kaart(img, 66, 10, pix, S_data, half)
    # assen: ka naar rechts, kb omhoog; merktekens op ±N/3, ±N/5, ±N/7 in beide richtingen
    for l in (3, 5, 7):
        d = int(round(N / l * pix))
        for sgn in (-1, 1):
            img.rect(66 + 128 * pix + sgn * d, 10 + 256 * pix, 66 + 128 * pix + sgn * d + 1, 10 + 256 * pix + 8, C.ZWART)
            img.rect(66 - 8, 10 + 128 * pix - sgn * d, 66, 10 + 128 * pix - sgn * d + 1, C.ZWART)
            img.text(66 + 128 * pix + sgn * d - 5, 10 + 256 * pix + 10, str(l), C.ZWART, 2)
    zoom = 24
    for (x0, y0, x1, y1) in [(66 + (128 - zoom) * pix, 10 + (128 - zoom) * pix, 66 + (128 + zoom) * pix, 10 + (128 + zoom) * pix)]:
        img.rect(x0, y0, x1, y0 + 2, (200, 40, 40)); img.rect(x0, y1 - 2, x1, y1, (200, 40, 40)); img.rect(x0, y0, x0 + 2, y1, (200, 40, 40)); img.rect(x1 - 2, y0, x1, y1, (200, 40, 40))
    # kleurbalk onderaan
    for x in range(0, 300):
        img.rect(300 + x, 820, 301 + x, 840, kl(10 ** (-1.5 + 3 * x / 300)))
    for t, lab in ((0, '0.03'), (100, '0.3'), (150, '1'), (200, '3'), (300, '30')): img.text(300 + t - 8, 844, lab, C.ZWART, 2)
    # radiaal profiel (data zwart, HL grijs, nul rood) als trap over de schillen
    P = Paneel(img, 60, 870, 890, 958, 0, 128, 0, 2.0)
    P.yas(1.0, k=1); P.lijn(0, 1, 128, 1, (160, 160, 160))
    for k, (r0, r1, sd, sh, m, sdv, s5) in enumerate(prof):
        P.vak(r0, 0, r1 - r0, m, (250, 200, 200)); P.lijn(r0, s5, r1, s5, (31, 119, 180), 1); P.lijn(r0, sd, r1, sd, C.ZWART, 3); P.lijn(r0, sh, r1, sh, (120, 120, 120), 1)
    P.xas(32, k=1); P.rand()
    img.text(8, 10, '07', C.ZWART, 3)
    img.save(C.OUT + '31V07_structuurfactor_uit.png')
def inn():
    img = C.Img(900, 1000, C.WIT); zoom = 24; pix = 900 // (2 * zoom)      # 18 px per bin
    kaart(img, 18, 10, pix, S_data, zoom)
    # ringen op |k| = 3, 6, 10, 14, 20 bins (schilgrenzen) en het nulniveau-profiel eronder
    cx, cy = 18 + zoom * pix, 10 + zoom * pix
    for r in (3, 6, 10, 14, 20):
        img.ring(cx, cy, r * pix, 1.2, (60, 60, 60))
        img.text(cx + int(r * pix * 0.707) + 3, cy - int(r * pix * 0.707) - 12, str(r), C.ZWART, 2)
    P = Paneel(img, 60, 900, 890, 995, 0, 24, 0, 2.0)
    P.yas(1.0, k=1); P.lijn(0, 1, 24, 1, (160, 160, 160))
    for (r0, r1, sd, sh, m, sdv, s5) in prof:
        if r0 >= 24: continue
        P.vak(r0, max(0, m - sdv), r1 - r0, 2 * sdv, (250, 200, 200)); P.lijn(r0, s5, r1, s5, (31, 119, 180), 1); P.lijn(r0, sd, r1, sd, C.ZWART, 3); P.lijn(r0, sh, r1, sh, (120, 120, 120), 1)
    P.xas(4, k=1); P.rand()
    img.save(C.OUT + '31V07_structuurfactor_in.png')
uit(); inn()
print(f'klaar {time.time() - T0:.1f} s')
