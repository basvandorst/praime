"""31V05: 2D-paarcorrelatie van het (a,b)-veld. g(Δa,Δb) = (aantal puntparen met verschuiving Δ) / Σ_i ρ_n(x_i+Δ), |Δ| ≤ 12,
met ρ_n = c·d(p)d(q) op toegestane cellen (naief model, zonder paarfactoren; bulk-referentiepunten a ≤ 200, doelcel in het veld).
HL-voorspelling (Hardy–Littlewood 1923, paren onafhankelijk in p en q): kans dat (p+h, q+h') beide priem zijn gegeven (p,q) priem
= π(p,h)·π(q,h'), π(x,0) = 1, π(x,h) = ½S(h)·d(x+h)·κ(x,h) voor even h (κ = 0 als x | h, anders (x−1)/(x−2)), 0 voor oneven h;
S(h) = 2C₂Π_{ℓ|h,ℓ>2}(ℓ−1)/(ℓ−2). Verschuiving (Δa,Δb) = ((h+h')/2, (h'−h)/2): pieken op de lijnen h = 0 (Δa = Δb, zelfde p)
en h' = 0 (Δa = −Δb, zelfde q) en daarbuiten op h, h' ∈ 6ℤ, dus Δa ≡ Δb ≡ 0 (mod 3).
Radiale g(r) als in de theorie van puntprocessen (Torquato–Stillinger 2003); Poisson: g ≡ 1."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C, r31_V_dicht as D
from r31_paneel import Paneel
T0 = time.time(); print(D.info())
def S(h):
    h = abs(h)
    if h == 0 or h % 2: return 0.0
    f = 2 * D.C2; n = h
    while n % 2 == 0: n //= 2
    while n > 1:
        p = C.spf[n]; f *= (p - 1) / (p - 2)
        while n % p == 0: n //= p
    return f
def pi_(x, h):
    if h == 0: return 1.0
    if h % 2: return 0.0
    if h % x == 0: return 0.0
    return 0.5 * S(h) * D.d(x + h) * (x - 1) / (x - 2)
_bulk = [(a, b) for a, b in D._cel if a <= 130]; _N = sum(1 for c in _bulk if c in D.PUNT)
def naief0(a, b): return D.d(a - b) * D.d(a + b) if D.toegestaan(a, b) else 0.0
cn = _N / sum(naief0(a, b) for a, b in _bulk)
def rho_n(a, b): return cn * naief0(a, b)
print(f'naief model: c = {cn:.3f}')
REF = [r for r in C.S if r[0] <= 200]; print(f'{len(REF)} referentiepunten (a ≤ 200)')
DM = 12; G = {}; GH = {}; NP = {}; EXP = {}
for da in range(-DM, DM + 1):
    for db in range(-DM, DM + 1):
        if da == 0 and db == 0: continue
        n = 0; e = 0.0; eh = 0.0; h, hh = da - db, da + db
        for a, b, m, p, q in REF:
            a2, b2 = a + da, b + db
            if not D.toegestaan(a2, b2): continue
            if (a2, b2) in D.PUNT: n += 1
            e += rho_n(a2, b2); eh += pi_(p, h) * pi_(q, hh)
        NP[(da, db)] = n; EXP[(da, db)] = e
        G[(da, db)] = n / e if e > 0 else float('nan'); GH[(da, db)] = eh / e if e > 0 else float('nan')
# samenvatting
def klasse(da, db):
    if (da + db) % 2: return 'pariteit (verboden)'
    if da == db: return 'zelfde p'
    if da == -db: return 'zelfde q'
    if da % 3 == 0 and db % 3 == 0: return "h,h' ∈ 6Z"
    return 'overig even'
from collections import defaultdict
KL = defaultdict(lambda: [0, 0.0, 0.0])
for k in G:
    kl = klasse(*k); KL[kl][0] += NP[k]; KL[kl][1] += EXP[k]; KL[kl][2] += GH[k] * EXP[k] if EXP[k] > 0 else 0.0
print('klasse                 paren   verwacht(naief)   g_obs   g_HL')
for kl, (n, e, eh) in KL.items(): print(f'{kl:22s} {n:6d}   {e:8.1f}        {n / e if e else 0:5.2f}   {eh / e if e else 0:5.2f}')
uit = [k for k in G if (k[0] + k[1]) % 2 == 0 and k[0] != k[1] and k[0] != -k[1]]
mo = sum(G[k] for k in uit) / len(uit); mh = sum(GH[k] for k in uit) / len(uit)
cov = sum((G[k] - mo) * (GH[k] - mh) for k in uit); r = cov / math.sqrt(sum((G[k] - mo) ** 2 for k in uit) * sum((GH[k] - mh) ** 2 for k in uit))
rms = math.sqrt(sum((G[k] - GH[k]) ** 2 for k in uit) / len(uit)); rms1 = math.sqrt(sum((G[k] - 1) ** 2 for k in uit) / len(uit))
print(f'buiten de diagonalen ({len(uit)} verschuivingen): correlatie g_obs–g_HL r = {r:.2f}; RMS(g_obs − g_HL) = {rms:.2f} tegen RMS(g_obs − 1) = {rms1:.2f}')
top = sorted(uit, key=lambda k: -G[k])[:10]
print('tien hoogste pieken buiten de diagonalen (Δa,Δb): g_obs / g_HL / paren:', ', '.join(f'({k[0]},{k[1]}) {G[k]:.2f}/{GH[k]:.2f}/{NP[k]}' for k in top))
laag = sorted(uit, key=lambda k: G[k])[:6]
print('zes laagste:', ', '.join(f'({k[0]},{k[1]}) {G[k]:.2f}/{GH[k]:.2f}/{NP[k]}' for k in laag))
print('diagonaal zelfde p: g(1,1), g(2,2), g(3,3), g(6,6) =', ', '.join(f'{G[(k, k)]:.2f} (HL {GH[(k, k)]:.2f})' for k in (1, 2, 3, 6)))
print('diagonaal zelfde q: g(1,-1), g(3,-3), g(6,-6) =', ', '.join(f'{G[(k, -k)]:.2f} (HL {GH[(k, -k)]:.2f})' for k in (1, 3, 6)))
# radiale g(r)
RB = [0.9, 1.5, 2.3, 3.2, 4.2, 5.2, 6.2, 7.2, 8.5, 10, 11.5, 13]
RAD = []
for i in range(len(RB) - 1):
    ks = [k for k in G if RB[i] <= math.hypot(*k) < RB[i + 1] and EXP[k] > 0]
    n = sum(NP[k] for k in ks); e = sum(EXP[k] for k in ks); eh = sum(GH[k] * EXP[k] for k in ks)
    ks2 = [k for k in ks if k[0] != k[1] and k[0] != -k[1]]; n2 = sum(NP[k] for k in ks2); e2 = sum(EXP[k] for k in ks2); eh2 = sum(GH[k] * EXP[k] for k in ks2)
    RAD.append((math.sqrt(RB[i] * RB[i + 1]), n / e, eh / e, n2 / e2 if e2 else float('nan'), eh2 / e2 if e2 else float('nan')))
print('radiaal r, g_obs, g_HL, (zonder diagonalen) g_obs, g_HL:', ', '.join(f'{r:.1f}: {a:.2f} {b:.2f} ({c:.2f} {d:.2f})' for r, a, b, c, d in RAD))
# ---------------------------------------------------------------- beelden
def tint(g):
    if g != g: return (235, 235, 235)
    t = min(g, 3.0) / 3.0
    if g <= 1: u = g; return (int(255 - 60 * u), int(255 - 90 * u), int(255 - 10 * u))   # wit → licht blauw bij 1
    return (int(195 + 60 * (t - 1 / 3) * 1.5), int(165 - 165 * (t - 1 / 3) * 1.5), int(245 - 220 * (t - 1 / 3) * 1.5))
W, H = 900, 900; img = C.Img(W, H, C.WIT); ZW = C.ZWART; GR = (120, 120, 120); RO = (214, 39, 40)
def kaart(P, M, fijn):
    for (da, db), g in M.items():
        if P.binnen(da, db): P.vak(da - .5, db - .5, 1, 1, tint(g))
    P.lijn(-DM - .5, 0, DM + .5, 0, GR); P.lijn(0, -DM - .5, 0, DM + .5, GR)
    if fijn:
        for (da, db), g in M.items():
            if P.binnen(da, db) and (da + db) % 2 == 0:
                P.tekst(da - .4, db + .15, f'{min(g, 9.99):.2f}' if g == g else '', ZW if g < 2 else C.WIT, 2)
P1 = Paneel(img, 30, 30, 450, 450, -DM - .5, DM + .5, -DM - .5, DM + .5); kaart(P1, G, False); P1.rand()
P2 = Paneel(img, 460, 30, 880, 450, -DM - .5, DM + .5, -DM - .5, DM + .5); kaart(P2, GH, False); P2.rand()
for P in (P1, P2):
    for v in (-12, -6, 6, 12): P.tekst(v - .3, -DM - .4, str(abs(v)), ZW, 2); P.tekst(-DM - .4, v + .3, str(abs(v)), ZW, 2)
ZOOM = (-6.5, 6.5, -6.5, 6.5); P1.kader(*ZOOM)
# radiale g(r)
P3 = Paneel(img, 50, 480, 880, 880, 0, 13, 0, 3.0); P3.rand(); P3.xas(2); P3.yas(0.5); P3.lijn(0, 1, 13, 1, GR, 2)
xs = [r for r, *_ in RAD]; R2 = [t for t in RAD if t[3] == t[3]]; xs2 = [t[0] for t in R2]
P3.kromme(xs, [min(b, 3) for r, a, b, c, d in RAD], ZW, 2); P3.kromme(xs, [min(a, 3) for r, a, b, c, d in RAD], RO, 2)
P3.kromme(xs2, [min(d, 3) for r, a, b, c, d in R2], (160, 160, 160)); P3.kromme(xs2, [min(c, 3) for r, a, b, c, d in R2], (240, 150, 150))
for r, a, b, c, d in RAD: P3.stip(r, min(a, 3), 4, RO); P3.stip(r, min(b, 3), 3, ZW)
for r, a, b, c, d in R2: P3.stip(r, min(c, 3), 3, (240, 150, 150)); P3.stip(r, min(d, 3), 2, (160, 160, 160))
img.save(C.OUT + '31V05_paarcorrelatie2d_uit.png')
img2 = C.Img(900, 900, C.WIT); P = Paneel(img2, 0, 0, 900, 900, *ZOOM); kaart(P, G, True)
# HL-waarde eronder in rood
for (da, db), g in GH.items():
    if P.binnen(da, db) and (da + db) % 2 == 0: P.tekst(da - .4, db - .18, f'{min(g, 9.99):.2f}', RO, 2)
img2.save(C.OUT + '31V05_paarcorrelatie2d_in.png')
print('klaar', round(time.time() - T0, 1), 's')
