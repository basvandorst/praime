"""31V04: richtingsroos. Fano-factor F = Σ(N−E)²/ΣE van tellingen in smalle stroken (breedte w = 1 of 3 cellen, lengte 40)
in 12 richtingen θ = 0°, 15°, …, 165° in het (a,b)-veld (0° = rij b const, 45° = q-lijn a+b const… let op: richting 45° loopt
LANGS a−b = const = p-lijn; 135° loopt langs a+b = const = q-lijn; 90° = kolom a const = Goldbach-lijn p+q = 2a),
plus hyperboolsegmenten a²−b² ∈ [m, m+Δ) met |a−a₀| ≤ 20 (lokaal, de m-ordening) en volledige m-vensters (de 1D-lijst).
Drie verwachtingsmodellen, om richtingen eerlijk te vergelijken: 'naief' ρ = c·d(p)d(q) (symmetrisch in a en b, zonder paarfactor),
'HL-b' met C₂Π(b) (Hardy–Littlewood 1923 voor q − p = 2b) en 'HL-a' met C₂Π(a) (HL/Goldbach voor p + q = 2a); elk met de ℓ = p-correctie.
Stroken toevallig geplaatst (600 per richting en breedte), geheel in het veld, E > 0. Poisson: F = 1; de 1D-lijstgaten gaven var/gem ≈ ½."""
import sys, math, time, random
sys.path.insert(0, 'code'); rnd = random.Random(31)
import r31_common as C, r31_V_dicht as D
from r31_paneel import Paneel
T0 = time.time(); print(D.info())
# --- drie dichtheidsmodellen
def corr_p(p, x):   # ℓ = p-correctie: q ≡ 0 (mod p) als p | x, anders (p−1)/(p−2)
    return 0.0 if x % p == 0 else (p - 1) / (p - 2)
def naief0(a, b): return D.d(a - b) * D.d(a + b) * corr_p(a - b, b) if D.toegestaan(a, b) else 0.0
def hlb0(a, b): return D.rho0(a, b)
def hla0(a, b): return D.C2 * D.Pi(a) * D.d(a - b) * D.d(a + b) * corr_p(a - b, a) if D.toegestaan(a, b) else 0.0
OVERL = (2 / 3) * (4 / 5) * (6 / 7)                     # kans dat een oneven getal 3, 5 en 7 overleeft
def wiel0(a, b):
    """Wiel-nulmodel: cellen met 3, 5 of 7 | p of q (p, q > 7) zijn leeg, de rest draagt de dichtheid; onafhankelijke cellen."""
    if not D.toegestaan(a, b): return 0.0
    p, q = a - b, a + b; f = 1.0
    for x in (p, q):
        if x > 7:
            if x % 3 == 0 or x % 5 == 0 or x % 7 == 0: return 0.0
            f /= OVERL
    return min(1.0, D.d(p) * D.d(q) * f)
_bulk = [(a, b) for a, b in D._cel if a <= 130]; _N = sum(1 for c in _bulk if c in D.PUNT)
MOD = {}
for naam, f0 in (('naief', naief0), ('HL-b', hlb0), ('HL-a', hla0), ('wiel', wiel0)):
    c = _N / sum(f0(a, b) for a, b in _bulk); MOD[naam] = (lambda a, b, f0=f0, c=c: min(1.0, c * f0(a, b))); print(f'kalibratie {naam}: c = {c:.3f}')
def bernoulli(cellen, f):
    """Fano-factor als de cellen onafhankelijk bezet zijn met kans f(cel): Σf(1−f)/Σf (hoogstens één punt per cel)."""
    sE = sV = 0.0
    for cl in cellen:
        for c in cl:
            v = f(*c); sE += v; sV += v * (1 - v)
    return sV / sE if sE else float('nan')
# --- strooksjablonen
LEN = 40
def sjabloon(theta, w):
    t = (math.cos(theta), math.sin(theta)); n = (-t[1], t[0]); out = []
    for da in range(-LEN // 2 - 2, LEN // 2 + 3):
        for db in range(-LEN // 2 - 2, LEN // 2 + 3):
            u = da * t[0] + db * t[1]; v = da * n[0] + db * n[1]
            if abs(v) <= w / 2 - 1e-9 + 1e-9 and abs(u) <= LEN / 2: out.append((da, db))
    return out
def meet(cellen, nmax=600):
    """cellen: lijst van celverzamelingen; geeft {model: (F, aantal, <N>)}"""
    uit = {'B-naief': (bernoulli(cellen, MOD['naief']), 0, 0), 'B-wiel': (bernoulli(cellen, MOD['wiel']), 0, 0)}
    for naam, f in MOD.items():
        if naam == 'wiel': continue
        sq = sE = sN = 0.0; k = 0
        for cl in cellen:
            n, e = D.tel(cl, f)
            if e <= 0: continue
            sq += (n - e) ** 2; sE += e; sN += n; k += 1
        uit[naam] = (sq / sE if sE else float('nan'), k, sN / k if k else 0)
    return uit
def strook_sets(theta, w, n=600):
    sj = sjabloon(theta, w); out = []; pogingen = 0
    while len(out) < n and pogingen < 20000:
        pogingen += 1; a0 = rnd.randrange(15, 135); b0 = rnd.randrange(1, 90)
        cl = [(a0 + da, b0 + db) for da, db in sj]
        if all(D.in_veld(c) for c in cl): out.append(cl)
    return out
HOEKEN = list(range(0, 180, 15)); RES = {}
def regel(naam, r): return (f'{naam:30s} F(naief) {r["naief"][0]:5.2f}  F(HL-b) {r["HL-b"][0]:5.2f}  F(HL-a) {r["HL-a"][0]:5.2f}  <N> {r["naief"][2]:5.1f}'
                             f'  | onafh. cellen: naief {r["B-naief"][0]:4.2f}  wiel-105 {r["B-wiel"][0]:4.2f}')
for g in HOEKEN:
    r1 = meet(strook_sets(math.radians(g), 1)); r3 = meet(strook_sets(math.radians(g), 3)); RES[g] = (r1, r3)
    print(regel(f'{g:3d}° w=1', r1)); print(regel(f'{g:3d}° w=3', r3))
# --- hyperboolsegmenten en m-vensters
CEL_M = {}
for a, b in D._cel: CEL_M.setdefault(a * a - b * b, []).append((a, b))
def hyper_lokaal(delta, n=600):
    out = []; pogingen = 0
    while len(out) < n and pogingen < 20000:
        pogingen += 1; a0 = rnd.randrange(35, 125); b0 = rnd.randrange(1, 80); m0 = a0 * a0 - b0 * b0
        if m0 < 200 or m0 + delta > C.mN: continue
        cl = [c for m in range(m0 | 1, m0 + delta, 2) for c in CEL_M.get(m, []) if abs(c[0] - a0) <= 20]
        if len(cl) >= 10: out.append(cl)
    return out
def m_vensters(delta):
    return [[c for m in range(m0, m0 + delta) for c in CEL_M.get(m, [])] for m0 in range(1001, C.mN - delta, delta)]
EXTRA = {}
for delta in (30, 50, 80):
    EXTRA[('hyper', delta)] = meet(hyper_lokaal(delta))
    print(regel(f'hyperboolsegm. Δm={delta} |a−a0|≤20', EXTRA[('hyper', delta)]))
for delta in (20, 40, 80, 160):
    EXTRA[('m', delta)] = meet(m_vensters(delta))
    print(regel(f'volledig m-venster Δm={delta} ({EXTRA[("m", delta)]["naief"][1]})', EXTRA[('m', delta)]))
# ter vergelijking: schijven R = 6 (V01) onder dezelfde modellen
sch = []
while len(sch) < 300:
    cl = D.schijfcellen(rnd.randrange(15, 135), rnd.randrange(1, 90), 6)
    if all(D.in_veld(c) for c in cl): sch.append(cl)
print(regel('schijf R=6 (300 toevallig)', meet(sch)))
# gaten-controle: var/gem van de gaten van de 3000 m's (CV²), ter vergelijking met de ½
M = [r[2] for r in C.S]; g = [M[i + 1] - M[i] for i in range(len(M) - 1)]; mg = sum(g) / len(g)
print(f'gaten langs m: gemiddeld {mg:.2f}, var/gem² (CV²) = {sum((x - mg) ** 2 for x in g) / len(g) / mg ** 2:.3f} (ruw, zonder ontvouwen)')
# ---------------------------------------------------------------- beelden
W, H = 900, 900; img = C.Img(W, H, C.WIT); ZW = C.ZWART; GR = (120, 120, 120)
RO = (214, 39, 40); BL = (31, 119, 180); GN = (44, 160, 44); OR = (255, 127, 14)
def rad(F): return max(0.0, math.log2(max(F, 1e-3)) + 3)          # F = 1/8 → 0, F = 1 → 3, F = 8 → 6
def roos(P, w_idx, titelkleur):
    for F, kl, dik in ((0.5, (200, 200, 200), 1), (1, GR, 2), (2, (200, 200, 200), 1), (4, (200, 200, 200), 1), (8, (225, 225, 225), 1)):
        r = rad(F); n = 90
        for i in range(n):
            t0 = 2 * math.pi * i / n; t1 = 2 * math.pi * (i + 1) / n
            P.lijn(r * math.cos(t0), r * math.sin(t0), r * math.cos(t1), r * math.sin(t1), kl, dik)
    for g in (0, 45, 90, 135):
        t = math.radians(g); P.lijn(-6 * math.cos(t), -6 * math.sin(t), 6 * math.cos(t), 6 * math.sin(t), C.RASTER)
    for naam, kl in (('B-wiel', (170, 170, 170)), ('naief', RO), ('HL-b', BL), ('HL-a', GN)):
        pts = []
        for g in HOEKEN + [h + 180 for h in HOEKEN] + [0]:
            F = RES[g % 180][w_idx][naam][0]; r = rad(F); t = math.radians(g); pts.append((r * math.cos(t), r * math.sin(t)))
        for i in range(len(pts) - 1): P.lijn(pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1], kl, 2)
        for x, y in pts: P.stip(x, y, 3, kl)
    # hyperboolsegment (lokaal, Δ=50) en m-venster (Δ=40) als losse merktekens op de lokale hyperboolrichting ≈ 70°
    for key, kl, t in ((('hyper', 50), OR, math.radians(70)), (('m', 40), ZW, math.radians(70))):
        F = EXTRA[key]['naief'][0]; r = rad(F)
        for s in (1, -1): P.stip(s * r * math.cos(t), s * r * math.sin(t), 5, kl)
    for F in (0.5, 1, 2, 4): P.tekst(rad(F) * math.cos(0.3) + 0.1, rad(F) * math.sin(0.3), f'{F:g}', ZW, 2)
P1 = Paneel(img, 20, 20, 450, 450, -6.5, 6.5, -6.5, 6.5); roos(P1, 0, ZW); P1.tekstpx(8, 8, '1', ZW, 3)
P2 = Paneel(img, 450, 20, 880, 450, -6.5, 6.5, -6.5, 6.5); roos(P2, 1, ZW); P2.tekstpx(8, 8, '3', ZW, 3)
# veld met voorbeeldstroken
VB = [(0, 1, (60, 14), RO), (45, 1, (95, 30), BL), (45, 1, (108, 47), BL), (90, 1, (104, 46), GN), (135, 1, (73, 50), (150, 50, 150)), (135, 1, (90, 59), (150, 50, 150)), (30, 3, (112, 20), OR)]
def veld(P, fijn):
    for g, w, (a0, b0), kl in VB:
        cl = [(a0 + da, b0 + db) for da, db in sjabloon(math.radians(g), w)]
        licht = tuple(int(255 - (255 - c) * 0.35) for c in kl)
        for a, b in cl: P.vak(a - .5, b - .5, 1, 1, licht)
    # hyperboolsegment
    a0, b0 = 84, 40; m0 = a0 * a0 - b0 * b0; hs = [c for m in range(m0 | 1, m0 + 50, 2) for c in CEL_M.get(m, []) if abs(c[0] - a0) <= 20]
    for a, b in hs: P.vak(a - .5, b - .5, 1, 1, (200, 200, 200))
    if fijn:
        for a in range(int(P.x0), int(P.x1) + 1):
            for b in range(int(P.y0), int(P.y1) + 1):
                if D.toegestaan(a, b): P.stip(a, b, 1.5, (190, 190, 185))
    for a, b, m, p, q in C.S:
        if P.binnen(a, b): P.stip(a, b, 3.5 if fijn else 1.6, ZW if fijn else C.kleur(p))
    for g, w, (a0, b0), kl in VB + [(None, None, (a0, b0), ZW)]:
        cl = hs if g is None else [(a0 + da, b0 + db) for da, db in sjabloon(math.radians(g), w)]
        n, e = D.tel(cl, MOD['naief']); xa = max(a for a, b in cl); ya = max(b for a, b in cl)
        if fijn: P.tekst(xa + 1, ya + 0.5, f'{n}', kl, 3); P.tekst(xa + 1, ya - 2, f'{e:.1f}', kl, 2)
P3 = Paneel(img, 50, 470, 880, 890, 0, 160, 0, 80); P3.rand(); veld(P3, False); P3.xas(20); P3.yas(20)
ZOOM = (40, 136, 0, 70); P3.kader(*ZOOM)
img.save(C.OUT + '31V04_richtingsroos_uit.png')
img2 = C.Img(900, 660, C.WIT); P = Paneel(img2, 0, 0, 900, 660, *ZOOM); veld(P, True); P.xas(10); P.yas(10)
img2.save(C.OUT + '31V04_richtingsroos_in.png')
print('klaar', round(time.time() - T0, 1), 's')
