"""31V06: naaste-buur-afstand in (a,b) (Euclidisch, roosterpunten) genormaliseerd met lokale dichtheid tegen Hertz 1909
(Poisson: P(r_nn > r) = exp(−πρr²)) en tegen een Bernoulli-nulmodel op hetzelfde masker met dezelfde lokale dichtheid;
Voronoi-celoppervlak (BFS in L1, zoals 31-20) genormaliseerd op het lokale gemiddelde tegen Poisson-Voronoi gamma(k ≈ 3,6)
(Ferenc–Néda 2007: k = 3,5 voor d = 2 uit (3d+1)/2; fit 3,6)."""
import sys, math, time, random
from collections import deque
sys.path.insert(0, 'code')
import r31_common as C, r31_V_common as V
from r31_paneel import Paneel
T0 = time.time()
AM = 300; W = 10                                               # bulk voor Voronoi; dichtheidsvenster 21×21
rho = V.dichtheidskaart(V.PUNT, AM, W)
veld = [c for c in rho]                                        # veldcellen met a ≤ AM
def nn_stats(punten, rho_k):
    """Per punt: r_nn, ρ per oppervlakte-eenheid (= ρ_cel/2: veldcellen zijn de helft van het rooster), u = πρr²."""
    out = []
    for c in punten:
        if c[0] > AM - 15: continue                            # randzone van het raster weg (geldt gelijk voor echt en nul)
        r = V.naaste_buur(punten, c); rc = rho_k.get(c, 0.0)
        if rc > 0: out.append((c, r, rc / 2, math.pi * rc / 2 * r * r))
    return out
def voronoi(punten):
    """Multi-bron-BFS in L1 op 0…AM (31-20); celoppervlak = aantal veldcellen (m ≤ m_N) per site; randsites a > AM−15 weg."""
    sites = [c for c in punten if c[0] <= AM]
    lab = [[-1] * (AM + 1) for _ in range(AM + 1)]; Q = deque()
    for k, (a, b) in enumerate(sites): lab[a][b] = k; Q.append((a, b))
    while Q:
        x, y = Q.popleft(); k = lab[x][y]
        for u, w in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if 0 <= u <= AM and 0 <= w <= AM and lab[u][w] < 0: lab[u][w] = k; Q.append((u, w))
    opp = [0] * len(sites)
    for (a, b) in veld: opp[lab[a][b]] += 1                    # alleen veldcellen (a+b oneven, m ≤ m_N) tellen als oppervlak
    # normaliseer op het gemiddelde over de 50 dichtstbijzijnde sites (lokaal gemiddelde, modelvrij)
    res = []
    for k, (a, b) in enumerate(sites):
        if a > AM - 15: continue
        d = sorted(((x - a) ** 2 + (y - b) ** 2, j) for j, (x, y) in enumerate(sites))[:50]
        gem = sum(opp[j] for _, j in d) / len(d)
        res.append(((a, b), opp[k], opp[k] / gem))
    return sites, lab, res
echt_nn = nn_stats(V.PUNT, rho); sites, lab, echt_vor = voronoi(V.PUNT)
print(f'veld a ≤ {AM}: {len(veld)} veldcellen, {len(sites)} punten; NN-statistiek over {len(echt_nn)} punten, Voronoi over {len(echt_vor)} cellen')
# nulmodel: 8 Bernoulli-realisaties met dezelfde lokale dichtheid (en zelfde aantal punten), zelfde procedure
nul_nn, nul_vor = [], []
for z in range(8):
    P0 = V.bernoulli_nul(rho, 606 + z, len(sites)); r0 = V.dichtheidskaart(P0, AM, W)
    nul_nn += nn_stats(P0, r0); nul_vor += voronoi(P0)[2]
# strenger nulmodel: alleen cellen toegestaan mod 2, 3, 5 (lege diagonalen p = 9, 15, 21, 25, 27 … blijven leeg)
rho5 = V.dichtheidskaart(V.PUNT, AM, W, masker=V.toegestaan); nul5_nn, nul5_vor = [], []
for z in range(8):
    P0 = V.bernoulli_nul(rho5, 706 + z, len(sites)); r0 = V.dichtheidskaart(P0, AM, W)
    nul5_nn += nn_stats(P0, r0); nul5_vor += voronoi(P0)[2]
def samenvat(nn, vor, naam):
    u = [t[3] for t in nn]; rs = [t[1] * math.sqrt(t[2]) for t in nn]; A = [t[2] for t in vor]
    f_min = sum(1 for t in nn if t[1] < 1.5) / len(nn)
    vA = sum((x - 1) ** 2 for x in A) / (len(A) - 1)
    print(f'{naam}: ⟨r√ρ⟩ = {sum(rs) / len(rs):.3f} (Hertz 0,500), ⟨u⟩ = {sum(u) / len(u):.3f} (1), P(u>1) = {sum(1 for x in u if x > 1) / len(u):.3f} (e⁻¹ = 0,368), '
          f'aandeel r_nn = √2 (diagonale buur): {f_min:.3f}; Voronoi: var(A/Ā) = {vA:.3f} (gamma 3,6: {1 / 3.6:.3f}), max A/Ā = {max(A):.2f}')
    return sum(rs) / len(rs), vA, f_min
e = samenvat(echt_nn, echt_vor, 'echt'); n = samenvat(nul_nn, nul_vor, 'nul ' ); n5 = samenvat(nul5_nn, nul5_vor, 'nul235')
# verdeling van r_nn in roosterwaarden
from collections import Counter
ce = Counter(round(t[1] ** 2) for t in echt_nn); cn = Counter(round(t[1] ** 2) for t in nul_nn); c5 = Counter(round(t[1] ** 2) for t in nul5_nn)
print('r_nn² (echt %, nul %, nul235 %):', {k: (round(100 * ce[k] / len(echt_nn), 1), round(100 * cn[k] / len(nul_nn), 1), round(100 * c5[k] / len(nul5_nn), 1)) for k in sorted(set(ce) | set(cn))[:8]})
# ---------- beelden ----------
RO = (214, 39, 40); BL = (31, 119, 180); GR = (120, 120, 120)
ZOOM = (48, 72, 14, 38)
def uit():
    img = C.Img(900, 900, C.WIT)
    # bovenpaneel: veld 0…130 met Voronoi-cellen getint op A/Ā en de punten zwart
    P = Paneel(img, 0, 0, 900, 560, 0, 165, 0, 125)
    tint = {}
    for (c, A, An) in echt_vor: tint[c] = V.kleurschaal(0.5 + 0.5 * (An - 1) / 1.5)
    for a in range(166):
        for b in range(min(a, 126)):
            if 9 < a * a - b * b <= C.mN: s = sites[lab[a][b]]; P.vak(a - 0.5, b - 0.5, 1.02, 1.02, tint.get(s, C.LICHT))
    for (a, b) in V.PUNT:
        if a <= 165: P.stip(a, b, 1.4, C.ZWART)
    P.kader(*ZOOM); P.rand()
    # linksonder: histogram van u = πρr² (echt staven, nul rode trap, Hertz 1−e^{−u} als dichtheid e^{−u} zwart)
    H1 = Paneel(img, 40, 600, 450, 880, 0, 4, 0, 1.3)
    nb = 24; he = V.histogram([t[3] for t in echt_nn], 0, 4, nb); hn = V.histogram([t[3] for t in nul_nn], 0, 4, nb)
    V.staven(H1, he, 0, 4, (150, 190, 230))
    xs = [i * 4 / nb for i in range(nb + 1)]; H1.trap(xs, hn + [hn[-1]], RO, 2); h5 = V.histogram([t[3] for t in nul5_nn], 0, 4, nb); H1.trap(xs, h5 + [h5[-1]], BL, 2)
    H1.kromme([i / 50 for i in range(201)], [math.exp(-i / 50) for i in range(201)], C.ZWART, 2)
    H1.xas(1); H1.yas(0.5); H1.rand()
    # rechtsonder: histogram van A/Ā tegen gamma(3,6)
    H2 = Paneel(img, 490, 600, 890, 880, 0, 3, 0, 1.6)
    ae = V.histogram([t[2] for t in echt_vor], 0, 3, 30); an = V.histogram([t[2] for t in nul_vor], 0, 3, 30)
    V.staven(H2, ae, 0, 3, (150, 190, 230)); xs = [i / 10 for i in range(31)]; H2.trap(xs, an + [an[-1]], RO, 2); a5 = V.histogram([t[2] for t in nul5_vor], 0, 3, 30); H2.trap(xs, a5 + [a5[-1]], BL, 2)
    H2.kromme([i / 50 for i in range(151)], [V.gamma_pdf(i / 50, 3.6) for i in range(151)], C.ZWART, 2)
    H2.xas(1); H2.yas(0.5); H2.rand()
    img.text(8, 566, '06', C.ZWART, 3)
    img.save(C.OUT + '31V06_naastebuur_uit.png')
def inn():
    v = C.View(*ZOOM, W=900, H=900)
    x0, x1, y0, y1 = ZOOM
    for a in range(x0, x1 + 1):
        for b in range(y0, y1 + 1):
            if 9 < a * a - b * b <= C.mN and b >= 1:
                s = sites[lab[a][b]]; An = next((t[2] for t in echt_vor if t[0] == s), 1.0)
                v.vak(a - 0.5, b - 0.5, 1.02, 1.02, V.kleurschaal(0.5 + 0.5 * (An - 1) / 1.5))
                if V.toegestaan(a, b): v.stip(a, b, 2.2, (140, 140, 140))     # toegestaan mod 2,3,5 maar leeg: grijs
    for a in range(x0, x1 + 1):                                 # celgrenzen
        for b in range(y0, y1 + 1):
            if not (9 < a * a - b * b <= C.mN and b >= 1): continue
            if lab[a][b] != lab[a + 1][b]: v.lijn(a + 0.5, b - 0.5, a + 0.5, b + 0.5, (70, 70, 70))
            if lab[a][b] != lab[a][b + 1]: v.lijn(a - 0.5, b + 0.5, a + 0.5, b + 0.5, (70, 70, 70))
    for (c, r, rc, u) in echt_nn:                               # naaste-buur-verbinding (naar de eerste gevonden buur)
        a0, b0 = c
        if not (x0 - 1 <= a0 <= x1 + 1 and y0 - 1 <= b0 <= y1 + 1): continue
        for a in range(a0 - int(r) - 1, a0 + int(r) + 2):
            for b in range(b0 - int(r) - 1, b0 + int(r) + 2):
                if (a, b) in V.PUNT and (a, b) != c and abs((a - a0) ** 2 + (b - b0) ** 2 - r * r) < 1e-6:
                    v.lijn(a0, b0, a, b, RO); break
            else: continue
            break
    for (a, b) in V.PUNT: v.stip(a, b, 6, C.ZWART)
    v.save(C.OUT + '31V06_naastebuur_in.png')
uit(); inn()
print(f'klaar {time.time() - T0:.1f} s')
