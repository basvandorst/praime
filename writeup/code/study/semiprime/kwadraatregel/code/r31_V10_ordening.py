"""31V10: bepaalt de ordening de regelmaat? Dezelfde 3000 punten in zeven volgordes: op m (posities = oneven getallen), en als
ordeningen van de veldcellen (a+b oneven, b ≥ 1, p ≥ 3, m ≤ m_N; posities = cellen): op a dan b, op b dan a, op p dan q, op m over
de cellen, langs de Hilbert-kromme (Hilbert 1891; orde 9, 512×512, alleen a < 512), willekeurige permutatie van de cellen; en
willekeurige reële sleutels (continu Poisson). Gat = verschil in rang tussen opeenvolgende bezette posities, genormaliseerd op het
lokale gemiddelde over 50 buren; maat = var(u). Referenties: Poisson 1; Bernoulli-vulling met bezetting ρ̂: 1 − ρ̂ (geometrische gaten)."""
import sys, math, time, random
sys.path.insert(0, 'code')
import r31_common as C, r31_V_common as V
from r31_paneel import Paneel
T0 = time.time()
cellen = [(a, b) for p in range(3, 126, 2) for q in range(p + 2, C.mN // p + 1, 2) for a, b in [((p + q) // 2, (q - p) // 2)]]
print(f'{len(cellen)} veldcellen, 3000 bezet: ρ̂ = {3000 / len(cellen):.3f}, Bernoulli-referentie 1 − ρ̂ = {1 - 3000 / len(cellen):.3f}')
def xy2d(orde, x, y):
    d = 0; s = 1 << (orde - 1)
    while s > 0:
        rx = 1 if x & s else 0; ry = 1 if y & s else 0; d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1: x = s - 1 - x; y = s - 1 - y
            x, y = y, x
        s //= 2
    return d
def var_u(gaten, K=50):
    u = []
    for i in range(len(gaten)):
        lo, hi = max(0, i - K // 2), min(len(gaten), i + K // 2 + 1); u.append(gaten[i] / (sum(gaten[lo:hi]) / (hi - lo)))
    m = sum(u) / len(u); return sum((x - m) ** 2 for x in u) / (len(u) - 1), u
def autocorr(u, L=10):
    m = sum(u) / len(u); v = sum((x - m) ** 2 for x in u)
    return [sum((u[i] - m) * (u[i + l] - m) for i in range(len(u) - l)) / v for l in range(1, L + 1)]
def gaten_van(sleutel, cel_set=None, naam=''):
    """Rang van de bezette cellen in de ordening van cel_set (of van alle cellen) volgens sleutel; gaten = rangverschillen."""
    cs = cel_set if cel_set is not None else cellen
    orde = sorted(cs, key=sleutel); rang = {c: i for i, c in enumerate(orde)}
    bez = sorted(rang[c] for c in V.PUNT if c in rang)
    g = [bez[i + 1] - bez[i] for i in range(len(bez) - 1)]
    return g, len(bez), len(cs)
rnd = random.Random(1010)
resultaten = []
# 1. m op oneven getallen (klassiek)
ms = sorted(r[2] for r in C.S); g = [(ms[i + 1] - ms[i]) // 2 for i in range(len(ms) - 1)]
vu, u_m = var_u(g); rho = 3000 / ((C.mN - 9) // 2 + 1)
resultaten.append(('m (oneven getallen)', vu, 1 - rho, len(g), g, u_m))
# 2–7: ordeningen van de veldcellen
A = max(a for a, b in cellen) + 1; Bm = max(b for a, b in cellen) + 1
for naam, sl, cs in (('a dan b', lambda c: (c[0], c[1]), None), ('b dan a', lambda c: (c[1], c[0]), None),
                     ('p dan q', lambda c: (c[0] - c[1], c[0] + c[1]), None),
                     ('p dan q, alleen priemrijen', lambda c: (c[0] - c[1], c[0] + c[1]), [c for c in cellen if (c[0] - c[1]) in C.PRS]),
                     ('q dan p, alleen priemkolommen', lambda c: (c[0] + c[1], c[0] - c[1]), [c for c in cellen if (c[0] + c[1]) in C.PRS]),
                     ('m over cellen', lambda c: ((c[0] - c[1]) * (c[0] + c[1]), c[0]), None),
                     ('Hilbert orde 9 (a < 512)', lambda c: xy2d(9, c[0], c[1]), [c for c in cellen if c[0] < 512]),
                     ('willekeurige permutatie', lambda c: rnd.random(), None)):
    g, nb, nc = gaten_van(sl, cs); vu, u = var_u(g)
    resultaten.append((naam, vu, 1 - nb / nc, len(g), g, u))
# 8. continue willekeurige sleutels: exponentiële gaten
ks = sorted(rnd.random() for _ in range(3000)); g = [ks[i + 1] - ks[i] for i in range(2999)]; vu, u = var_u(g)
resultaten.append(('willekeurige reële sleutels', vu, 1.0, len(g), g, u))
print('ordening                       var(u)   1−ρ̂   var(u)/(1−ρ̂)   autocorrelatie u lag 1, 2, 3')
for naam, vu, ref, n, g, u in resultaten:
    ac = autocorr(u, 3)
    print(f'{naam:30s} {vu:6.3f}  {ref:5.3f}   {vu / ref:6.3f}        {ac[0]:+.3f} {ac[1]:+.3f} {ac[2]:+.3f}')
# dezelfde maat voor een wiel-Cramér-veld (zaad 808) in de m-ordening en de p-dan-q-ordening, ter vergelijking
sys.argv = ['x']; import importlib
# extra: priemgaten zelf (q langs één rij) als referentie voor 'p dan q'
pg = [(C.PR[i + 1] - C.PR[i]) // 2 for i in range(len(C.PR) - 1) if C.PR[i] >= 11]; vp, _ = var_u(pg)
print(f'ter vergelijking: gaten van de oneven priemen 11…{C.mN} (eenheid 2): var(u) = {vp:.3f}, Bernoulli 1 − ρ̂ = {1 - len(pg) / ((C.mN - 11) // 2):.3f}')
# ---------- beelden ----------
RO = (214, 39, 40); BL = (31, 119, 180); GR = (150, 150, 150)
def uit():
    img = C.Img(900, 450 + 58 * len(resultaten), C.WIT); n = len(resultaten)
    P = Paneel(img, 60, 20, 890, 420, 0, n, 0, 1.25)
    P.yas(0.25); P.lijn(0, 1, n, 1, (90, 90, 90), 1)
    for i, (naam, vu, ref, _, g, u) in enumerate(resultaten):
        P.vak(i + 0.2, 0, 0.6, min(vu, 1.24), C.ZWART if i == 0 else BL if i < 8 else GR)
        P.lijn(i + 0.1, ref, i + 0.9, ref, RO, 3)              # Bernoulli-referentie 1 − ρ̂
        P.tekst(i + 0.35, 1.22, str(i + 1), C.ZWART, 3); P.tekst(i + 0.15, min(vu, 1.1) + 0.06, f'{vu:.2f}', C.ZWART if vu < 1.2 else C.WIT, 2)
    P.rand()
    # stroken: u_i langs de ordening (eerste 900 gaten van elke ordening), kleur blauw klein … wit 1 … rood groot
    for i, (naam, vu, ref, _, g, u) in enumerate(resultaten):
        Y0 = 450 + i * 58
        for x in range(min(900, len(u))):
            img.rect(x, Y0, x + 1, Y0 + 44, V.kleurschaal(0.5 + 0.5 * (math.log(max(u[x], 0.05), 2)) / 2.5))
        img.text(4, Y0 + 46, str(i + 1), C.ZWART, 2)
    img.rect(300, 448, 302, 450 + 46, RO); img.rect(500, 448, 502, 450 + 46, RO); img.rect(300, 448, 502, 450, RO); img.rect(300, 494, 502, 496, RO)
    img.text(8, 2, '10', C.ZWART, 3)
    img.save(C.OUT + '31V10_ordening_uit.png')
def inn():
    img = C.Img(900, 900, C.WIT)
    naam, vu, ref, _, g, u = resultaten[0]; i0, i1 = 300, 500
    # boven: gaten langs m (eenheid 2) voor gat 300…500 als stammen, lokaal gemiddelde (50 buren) als rode lijn
    P = Paneel(img, 50, 20, 890, 420, i0, i1, 0, 14)
    P.yas(2, k=1)
    for i in range(i0, i1): P.lijn(i, 0, i, g[i], C.ZWART, 2)
    lm = [g[i] / u[i] for i in range(i0, i1)]; P.kromme(list(range(i0, i1)), lm, RO, 2)
    P.xas(50, k=2); P.rand()
    # midden: verdeling van u voor m-ordening (staven), p-dan-q priemrijen (blauwe trap), willekeurige permutatie (grijze trap), exponentieel (zwart)
    H = Paneel(img, 50, 450, 890, 700, 0, 4, 0, 2.2)
    nb = 40; V.staven(H, V.histogram(u, 0, 4, nb), 0, 4, (150, 190, 230)); xs = [k * 4 / nb for k in range(nb + 1)]
    hp = V.histogram(resultaten[4][5], 0, 4, nb); H.trap(xs, hp + [hp[-1]], BL, 2)
    hw = V.histogram(resultaten[8][5], 0, 4, nb); H.trap(xs, hw + [hw[-1]], GR, 2)
    H.kromme([k / 50 for k in range(201)], [math.exp(-k / 50) for k in range(201)], C.ZWART, 2)
    H.xas(1); H.yas(0.5); H.rand()
    # onder: autocorrelatie van u, lag 1…12, voor m (zwart), a dan b (blauw), p dan q priemrijen (groen), Hilbert (oranje), willekeurige permutatie (grijs)
    Q = Paneel(img, 50, 730, 890, 890, 0, 13, -0.25, 0.35)
    Q.yas(0.1, k=1); Q.lijn(0, 0, 13, 0, (90, 90, 90), 1)
    for k, (idx, c) in enumerate(((0, C.ZWART), (1, BL), (4, (44, 160, 44)), (7, (255, 127, 14)), (8, GR))):
        ac = autocorr(resultaten[idx][5], 12)
        for l in range(12): Q.vak(l + 1 - 0.4 + 0.16 * k, 0 if ac[l] > 0 else ac[l], 0.15, abs(ac[l]), c)
    Q.xas(1, k=1); Q.rand()
    img.save(C.OUT + '31V10_ordening_in.png')
uit(); inn()
print(f'klaar {time.time() - T0:.1f} s')
