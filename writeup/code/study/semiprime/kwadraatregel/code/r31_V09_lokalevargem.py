"""31V09: kaart van de lokale var/gem. Venster 24×24 roostercellen met 4×4 blokken van 6×6; per blok de telling n en de verwachting E
uit de HL-modeldichtheid van 31-46 op de cellen toegestaan mod 2·3·5, per venster gekalibreerd (c = Σn/ΣE); Fano = Σ(n−cE)²/Σ(cE) · 16/15.
Venster schuift met stap 6 over de hoorn (a ≤ 300). Kleur: blauw < 1, wit 1, rood > 1 (Poisson = 1). Zelfde kaart voor een Bernoulli-nul
op de toegestane cellen met dezelfde lokale dichtheid. Fano 1947 (dispersie-index); dichtheid Hardy–Littlewood 1923."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C, r31_V_common as V
from r31_paneel import Paneel
T0 = time.time(); AM = 300; B = 6; K = 4; STAP = 6; WIN = B * K
C2 = 0.6601618158
def hl(b):
    f = 2 * C2; n = b
    while n % 2 == 0: n //= 2
    while n > 1:
        p = C.spf[n]; f *= (p - 1) / (p - 2)
        while n % p == 0: n //= p
    return f
E = {}                                                        # modelverwachting per toegestane cel (mod 2·3·5), ongekalibreerd
for a in range(AM + 1):
    for b in range(a):
        if V.toegestaan(a, b): E[(a, b)] = 2 * hl(b) / (math.log(a - b) * math.log(a + b))
def kaart(punten):
    """Per vensterpositie (i,j) (linkeronderhoek, stap 6): Fano, aantal punten, aantal blokken met E > 0."""
    res = {}
    for i in range(0, AM - WIN + 1, STAP):
        for j in range(0, i + 1, STAP):
            ns, es = [], []
            for bi in range(K):
                for bj in range(K):
                    n = e = 0.0
                    for a in range(i + bi * B, i + bi * B + B):
                        for b in range(j + bj * B, j + bj * B + B):
                            if (a, b) in E: e += E[(a, b)]; n += (a, b) in punten
                    if e > 0: ns.append(n); es.append(e)
            if len(es) < 12 or sum(ns) < 12: continue        # venster moet (vrijwel) in de hoorn liggen en genoeg punten hebben
            c = sum(ns) / sum(es); F = sum((n - c * e) ** 2 for n, e in zip(ns, es)) / (c * sum(es)) * len(es) / (len(es) - 1)
            res[(i, j)] = (F, sum(ns), len(es))
    return res
echt = kaart(V.PUNT)
rho5 = V.dichtheidskaart(V.PUNT, AM, 10, masker=V.toegestaan)
nulk = [kaart(V.bernoulli_nul(rho5, 909 + z, sum(1 for c in V.PUNT if c[0] <= AM))) for z in range(3)]
def samenvat(k, naam):
    F = [v[0] for v in k.values()]; F.sort(); n = len(F)
    print(f'{naam}: {n} vensters, mediaan Fano {F[n // 2]:.2f}, gemiddeld {sum(F) / n:.2f}, aandeel < 1: {sum(1 for x in F if x < 1) / n:.2f}, aandeel < 0,5: {sum(1 for x in F if x < 0.5) / n:.2f}')
    # banden naar afstand tot de p = 3-rand (p-waarde van het venstermidden) en naar a
    for lo, hi in ((3, 24), (24, 60), (60, 120), (120, 300)):
        v = [F0 for (i, j), (F0, n0, nb) in k.items() if lo <= (i + WIN / 2) - (j + WIN / 2) < hi]
        if v: print(f'   p-band [{lo},{hi}): {len(v)} vensters, gemiddeld Fano {sum(v) / len(v):.2f}, mediaan {sorted(v)[len(v) // 2]:.2f}')
    return F[n // 2], sum(F) / n
fe = samenvat(echt, 'echt')
fn = [samenvat(k, f'nul{z}') for z, k in enumerate(nulk)]
# gewogen Fano over alle vensters samen (als één meting): Σ over vensters van Σ(n−cE)² / Σ cE
def totaal(punten):
    num = den = 0.0
    for i in range(0, AM - WIN + 1, WIN):                      # niet-overlappend
        for j in range(0, i + 1, WIN):
            ns, es = [], []
            for bi in range(K):
                for bj in range(K):
                    n = e = 0.0
                    for a in range(i + bi * B, i + bi * B + B):
                        for b in range(j + bj * B, j + bj * B + B):
                            if (a, b) in E: e += E[(a, b)]; n += (a, b) in punten
                    if e > 0: ns.append(n); es.append(e)
            if len(es) < 12 or sum(ns) < 12: continue
            c = sum(ns) / sum(es); num += sum((n - c * e) ** 2 for n, e in zip(ns, es)) * len(es) / (len(es) - 1); den += c * sum(es)
    return num / den
print(f'totale Fano (niet-overlappende vensters, blokken 6×6): echt {totaal(V.PUNT):.3f}; nul ' +
      ', '.join(f'{totaal(V.bernoulli_nul(rho5, 919 + z, sum(1 for c in V.PUNT if c[0] <= AM))):.3f}' for z in range(3)))
# ---------- beelden ----------
def kl(F): return V.kleurschaal(0.5 + 0.5 * math.log(max(F, 0.05), 2) / 2)      # log2-schaal: 0,25 blauw … 1 wit … 4 rood
ZOOM = (0, 78, 0, 78)
def uit():
    img = C.Img(900, 960, C.WIT)
    P = Paneel(img, 0, 0, 900, 900, -0.5, AM + 0.5, -0.5, AM + 0.5)
    # venstermiddens als vakken van STAP×STAP (overlappende vensters → gladde kaart); eerst de hoornachtergrond
    for a in range(AM + 1):
        for b in range(a):
            if 9 < a * a - b * b <= C.mN: P.vak(a - 0.5, b - 0.5, 1.02, 1.02, (240, 240, 236))
    for (i, j), (F, n, nb) in echt.items(): P.vak(i + WIN / 2 - STAP / 2, j + WIN / 2 - STAP / 2, STAP, STAP, kl(F))
    for (a, b) in V.PUNT:
        if a <= AM: P.stip(a, b, 0.6, (60, 60, 60))
    P.kader(*ZOOM); P.rand()
    for x in range(0, 300):
        img.rect(300 + x, 915, 301 + x, 935, kl(2 ** (-2 + 4 * x / 300)))
    for t, lab in ((0, '0.25'), (75, '0.5'), (150, '1'), (225, '2'), (300, '4')): img.text(300 + t - 8, 940, lab, C.ZWART, 2)
    img.text(8, 8, '09', C.ZWART, 3)
    img.save(C.OUT + '31V09_lokalevargem_uit.png')
def inn():
    v = C.View(*ZOOM, W=900, H=900)
    x0, x1, y0, y1 = ZOOM
    for a in range(x0, x1 + 1):
        for b in range(y0, y1 + 1):
            if (a, b) in E: v.vak(a - 0.5, b - 0.5, 1.02, 1.02, (215, 225, 240))
            elif 9 < a * a - b * b <= C.mN and b >= 1: v.vak(a - 0.5, b - 0.5, 1.02, 1.02, (240, 240, 236))
    # vensterkaart als achtergrondkleur per niet-overlappend venster (0,0), (24,0), (24,24), (48,0), (48,24) met de blokgrenzen
    for (i, j), (F, n, nb) in echt.items():
        if i % WIN or j % WIN or i + WIN > x1 + 1 or j + WIN > y1 + 1: continue
        for bi in range(K):
            for bj in range(K):
                a0, b0 = i + bi * B, j + bj * B
                nn = sum(1 for a in range(a0, a0 + B) for b in range(b0, b0 + B) if (a, b) in V.PUNT)
                ee = sum(E.get((a, b), 0.0) for a in range(a0, a0 + B) for b in range(b0, b0 + B))
                if ee > 0:
                    v.vak(a0 - 0.5, b0 - 0.5, B, B, kl(F)); v.tekst(a0 - 0.2, b0 + B - 0.9, str(nn), C.ZWART, 2)
        for t in range(K + 1):
            v.lijn(i + t * B - 0.5, j - 0.5, i + t * B - 0.5, j + WIN - 0.5, (120, 120, 120)); v.lijn(i - 0.5, j + t * B - 0.5, i + WIN - 0.5, j + t * B - 0.5, (120, 120, 120))
        v.lijn(i - 0.5, j - 0.5, i + WIN - 0.5, j - 0.5, C.ZWART); v.lijn(i - 0.5, j - 0.5, i - 0.5, j + WIN - 0.5, C.ZWART)
        v.lijn(i + WIN - 0.5, j - 0.5, i + WIN - 0.5, j + WIN - 0.5, C.ZWART); v.lijn(i - 0.5, j + WIN - 0.5, i + WIN - 0.5, j + WIN - 0.5, C.ZWART)
        v.tekst(i + WIN - 6.8, j + 1.3, f'{F:.2f}', (200, 40, 40), 3)
    for (a, b) in V.PUNT: v.stip(a, b, 5, C.ZWART)
    v.save(C.OUT + '31V09_lokalevargem_in.png')
uit(); inn()
print(f'klaar {time.time() - T0:.1f} s')
