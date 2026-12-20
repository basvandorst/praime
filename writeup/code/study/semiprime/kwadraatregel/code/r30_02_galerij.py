"""Rastergalerij: dezelfde getallen (eerste 3000 oneven semipriemen p<q en de oneven priemen tot m_N) in veertien vormen."""
import math, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from r19_common import Img
LIM = 20000
spf = [0] * (LIM + 1)
for i in range(2, LIM + 1):
    if spf[i] == 0:
        for j in range(i, LIM + 1, i):
            if spf[j] == 0: spf[j] = i
SEMI = []
for m in range(9, LIM + 1, 2):
    p = spf[m]; q = m // p
    if q > p and spf[q] == q: SEMI.append(((p + q) // 2, (q - p) // 2, m, p, q))
N = 3000; S = SEMI[:N]; mN = S[-1][2]
PR = [i for i in range(3, mN + 1, 2) if spf[i] == i]
PRS = set(PR); SEMD = {r[2]: r for r in S}
KLEUR = {3: (214, 39, 40), 5: (255, 127, 14), 7: (188, 189, 34), 11: (44, 160, 44), 13: (31, 119, 180)}
GRIJS = (120, 90, 170); ZWART = (20, 20, 20); LICHT = (236, 236, 232); WIT = (255, 255, 255)
def kleur(p): return KLEUR.get(p, GRIJS)
OUT = 'results/beelden/'; out = []
def W(*a): out.append(' '.join(str(x) for x in a)); print(*a)
W(f'N={N}, m_N={mN}, priemen tot m_N: {len(PR)} (oneven)')

# a. Ulam-spiraal
def ulam(n):
    if n == 1: return (0, 0)
    k = math.ceil((math.sqrt(n) - 1) / 2); t = 2 * k + 1; m = t * t; t -= 1
    if n >= m - t: return (k - (m - n), -k)
    m -= t
    if n >= m - t: return (-k, -k + (m - n))
    m -= t
    if n >= m - t: return (-k + (m - n), k)
    return (k, k - (m - n - t))
K = math.ceil((math.sqrt(mN) - 1) / 2); cel = max(1, 1000 // (2 * K + 1)); Wd = (2 * K + 1) * cel
img = Img(Wd, Wd)
diag = {}
for n in range(1, mN + 1):
    x, y = ulam(n); px, py = (x + K) * cel, (K - y) * cel
    if n in PRS: img.rect(px, py, px + cel, py + cel, ZWART); diag[x - y] = diag.get(x - y, 0) + 1
    elif n in SEMD: img.rect(px, py, px + cel, py + cel, kleur(SEMD[n][3]))
    elif n % 2 == 1: img.rect(px, py, px + cel, py + cel, LICHT)
img.save(OUT + '19a_ulam.png')
top = sorted(diag.values(), reverse=True)[:5]; ndiag = 2 * (2 * K + 1) - 1
W(f'a Ulam: raster {2*K+1}x{2*K+1}, {len(PR)} priemen, {N} semipriemen; drukste 5 diagonalen (x−y=c) dragen {sum(top)} priemen = {sum(top)/len(PR):.3f} tegen {5/ndiag:.3f} bij gelijkmatig')

# b. Sacks-spiraal
Sz = 1000; c0 = Sz / 2; sc = (Sz / 2 - 6) / math.sqrt(mN)
img = Img(Sz, Sz); nab = 0
for n in range(1, mN + 1):
    r = math.sqrt(n); th = 2 * math.pi * r; x = c0 + sc * r * math.cos(th); y = c0 - sc * r * math.sin(th)
    if n in PRS: img.disc(x, y, 2.2, ZWART)
    elif n in SEMD: img.disc(x, y, 1.6, kleur(SEMD[n][3]))
    if n in PRS and abs(((th + math.pi) % (2 * math.pi)) - math.pi) < 0.35: nab += 1
img.save(OUT + '19b_sacks.png')
W(f'b Sacks: priemen binnen 0,35 rad van de kwadratenstraal (hoek 0): {nab} van {len(PR)} = {nab/len(PR):.3f} tegen {0.7/(2*math.pi):.3f} gelijkmatig (Euler-kromme n²+n+41 ligt vlak naast de straal)')

# c. Klauber-driehoek
R = math.ceil(math.sqrt(mN)); cel = max(1, 1000 // (2 * R - 1)); Wd = (2 * R - 1) * cel
img = Img(Wd, R * cel); kol = {}; kols = {}
for k in range(1, R + 1):
    lo, hi = (k - 1) ** 2 + 1, k * k
    for n in range(lo, hi + 1):
        if n > mN: break
        i = n - lo; x0 = (R - k + i) * cel; y0 = (k - 1) * cel; c = i - (k - 1)
        if n in PRS: img.rect(x0, y0, x0 + cel, y0 + cel, ZWART); kol[c] = kol.get(c, 0) + 1
        elif n in SEMD: img.rect(x0, y0, x0 + cel, y0 + cel, kleur(SEMD[n][3])); kols[c] = kols.get(c, 0) + 1
        elif n % 2 == 1: img.rect(x0, y0, x0 + cel, y0 + cel, LICHT)
img.save(OUT + '19c_klauber.png')
bk = sorted(kol.items(), key=lambda t: -t[1])[:4]
W(f'c Klauber: {R} rijen; drukste priemkolommen (afstand c tot het midden k²−k+1 … ): {bk}; de middenkolom c=0 (n=k²−k+1) heeft {kol.get(0,0)} priemen, kolom c=0 semipriemen {kols.get(0,0)}; even kolommen zijn leeg omdat k²−k+1+c de pariteit van c+1 heeft')

# d. modulo-rasters
for M, cw, rh, nmax in [(6, 100, 1, 7200), (30, 36, 2, 15690), (210, 5, 14, 15750)]:
    rows = nmax // M + 1; img = Img(M * cw, rows * rh); bezet_s = set(); bezet_p = set()
    for n in range(1, min(nmax, mN) + 1):
        x0 = (n % M) * cw; y0 = (n // M) * rh
        if n in PRS: img.rect(x0, y0, x0 + cw, y0 + rh, ZWART); bezet_p.add(n % M)
        elif n in SEMD: img.rect(x0, y0, x0 + cw, y0 + rh, kleur(SEMD[n][3])); bezet_s.add(n % M)
    for c in range(1, M): img.rect(c * cw, 0, c * cw + 1, rows * rh, (210, 210, 205))
    img.save(OUT + f'19d_mod{M}.png')
    W(f'd mod {M}: semipriemen in {len(bezet_s)} van de {M} kolommen, priemen in {len(bezet_p)} (coprime + de kleine priemen zelf); lege kolommen semipriemen: {sorted(set(range(M))-bezet_s)[:12]}{"…" if M-len(bezet_s)>12 else ""}')

# e. lagenraster
ps = sorted({r[3] for r in S}); rij = {p: i for i, p in enumerate(ps)}
Wd, rh = 1100, 28; img = Img(Wd, (len(ps) + 2) * rh); L0, L1 = math.log(3), math.log(mN)
X = lambda v: int(40 + (Wd - 60) * (math.log(v) - L0) / (L1 - L0))
for pr in PR: img.rect(X(pr), 4, X(pr) + 1, rh - 4, ZWART)
for a, b, m, p, q in S: y = (rij[p] + 1) * rh; img.rect(X(m), y + 4, X(m) + 2, y + rh - 4, kleur(p))
for i in range(len(ps) + 2): img.rect(0, i * rh, Wd, i * rh + 1, (220, 220, 215))
img.save(OUT + '19e_lagen.png')
tel3 = sum(1 for r in S if r[3] == 3)
W(f'e lagen: {len(ps)} lagen (p = 3 … {ps[-1]}); laag p is de priemrij verschoven met ln p (exact: m = p·q); laag 3 draagt {tel3} = {tel3/N:.2f}, laag ≥ 17 samen {sum(1 for r in S if r[3]>=17)}; bovenste rij = de priemen zelf')

# f. kwadraatrooster (b², a²) voor a ≤ 125 (de hoek)
A = int(math.sqrt(mN)) + 1; H = S_h = [r for r in S if r[0] <= A]
Sz = 1000; sc = (Sz - 20) / (A * A); img = Img(Sz, Sz)
for t in range(0, A * A, max(1, A * A // 400)):
    for m in (15, mN):
        x = 10 + sc * t; y = Sz - 10 - sc * (t + m)
        if 0 <= y < Sz: img.put(int(x), int(y), (200, 160, 40))
for a, b, m, p, q in H: img.disc(10 + sc * b * b, Sz - 10 - sc * a * a, 2.5, kleur(p))
for pr in PR:
    a, b = (pr + 1) // 2, (pr - 1) // 2
    if a <= A: img.disc(10 + sc * b * b, Sz - 10 - sc * a * a, 2.0, ZWART)
img.save(OUT + '19f_kwadraatrooster.png')
W(f'f kwadraatrooster: {len(H)} semipriemen met a ≤ {A}; alle tussen y = x + 15 en y = x + {mN}: {all(15 <= r[0]**2-r[1]**2 <= mN for r in H)}; priemen (zwart) liggen op y = x + p met b = a − 1, dus vlak boven de diagonaal')

# g. log-assen (ln p, ln q)
Sz = 1000; img = Img(Sz, Sz); lp0, lp1 = math.log(3), math.log(max(r[3] for r in S)) + 0.1; lq0, lq1 = math.log(5), math.log(max(r[4] for r in S)) + 0.1
X = lambda v: int(30 + (Sz - 50) * (math.log(v) - lp0) / (lp1 - lp0)); Y = lambda v: int(Sz - 30 - (Sz - 50) * (math.log(v) - lq0) / (lq1 - lq0))
for m in (15, mN):
    for i in range(0, 1200):
        lp = lp0 + (lp1 - lp0) * i / 1200; lq = math.log(m) - lp
        if lq0 <= lq <= lq1: img.put(X(math.exp(lp)), Y(math.exp(lq)), (200, 160, 40))
for a, b, m, p, q in S: img.disc(X(p), Y(q), 2.2, kleur(p))
img.save(OUT + '19g_logassen.png')
kolp = {}
for r in S: kolp[r[3]] = kolp.get(r[3], 0) + 1
W(f'g log-assen: strook ln 15 ≤ x + y ≤ ln {mN} bevat alle {N} (controle {all(15<=r[2]<=mN for r in S)}); kolommen = priemen p, hoogte per kolom {[kolp[p] for p in ps[:8]]} voor p = {ps[:8]}: elke kolom is de priemrij q ∈ (p, m_N/p]')

# h. Pythagoras-paar (2ab, a²+b²)
Sz = 1000; H = [r for r in S if r[0] <= A]; vmax = max(r[0] ** 2 + r[1] ** 2 for r in H); sc = (Sz - 20) / vmax
img = Img(Sz, Sz)
for a, b, m, p, q in H: img.disc(10 + sc * 2 * a * b, Sz - 10 - sc * (a * a + b * b), 2.5, kleur(p))
npt = 0
for pr in PR:
    if (pr * pr + 1) // 2 <= vmax: img.disc(10 + sc * (pr * pr - 1) // 2, Sz - 10 - sc * (pr * pr + 1) // 2, 2.0, ZWART); npt += 1
img.save(OUT + '19h_pythagoras.png')
W(f'h Pythagoras: {len(H)} drietallen (m, 2ab, a²+b²) uit de hoek, alle primitief (ggd(a,b)=1 bewezen); {npt} priem-drietallen (p, (p²−1)/2, (p²+1)/2) op de parabool y = √(x²+... ) vlak langs de diagonaal; de semipriemen liggen tussen de hyperbolen y² − x² = 15² en = {mN}²')

# i. bitraster
def bits(lijst, nb, pad, kl):
    cw = max(4, 840 // nb); img = Img(nb * cw, len(lijst))
    freq = [0] * nb
    for y, (n, c) in enumerate(lijst):
        for j in range(nb):
            if (n >> j) & 1: img.rect((nb - 1 - j) * cw, y, (nb - j) * cw - 1, y + 1, c); freq[j] += 1
    img.save(OUT + pad); return [f / len(lijst) for f in freq]
nb = mN.bit_length()
fs = bits([(r[2], kleur(r[3])) for r in S[:1000]], nb, '19i_bits_semi.png', None)
fp = bits([(pr, ZWART) for pr in PR[:1000]], PR[999].bit_length(), '19i_bits_priem.png', None)
W(f'i bits (eerste 1000): bit0 altijd 1; bit1-frequentie semipriemen {fs[1]:.3f} (m ≡ 3 mod 4), priemen {fp[1]:.3f}; bit2 {fs[2]:.3f} / {fp[2]:.3f}; hogere bits ≈ 0,5 (semi {[round(f,2) for f in fs[3:8]]}) — het bitraster is ruis boven bit 2, de kolommen links zijn de grootte')

# j. gatenkaart
def gaten(lijst): return [lijst[i + 1] - lijst[i] for i in range(len(lijst) - 1)]
gs, gp = gaten([r[2] for r in S]), gaten(PR)
def kaart(g, gmax, cel):
    n = gmax // 2; img = Img(n * cel + 1, n * cel + 1); tel = {}
    for i in range(len(g) - 1):
        if g[i] <= gmax and g[i + 1] <= gmax: k = (g[i] // 2 - 1, g[i + 1] // 2 - 1); tel[k] = tel.get(k, 0) + 1
    mx = max(tel.values())
    for (x, y), v in tel.items():
        f = (v / mx) ** 0.5; c = (int(255 - 215 * f), int(255 - 180 * f), int(255 - 60 * f))
        img.rect(x * cel, (n - 1 - y) * cel, x * cel + cel - 1, (n - y) * cel - 1, c)
    return img, tel
img, ts = kaart(gs, 40, 24); img.save(OUT + '19j_gaten_semi.png')
img2, tp = kaart(gp, 80, 12); img2.save(OUT + '19j_gaten_priem.png')
def corr(g):
    x, y = g[:-1], g[1:]; mx, my = sum(x) / len(x), sum(y) / len(y)
    return sum((u - mx) * (v - my) for u, v in zip(x, y)) / math.sqrt(sum((u - mx) ** 2 for u in x) * sum((v - my) ** 2 for v in y))
W(f'j gaten: semipriemen gemiddeld gat {sum(gs)/len(gs):.2f}, drukste paren {sorted(ts.items(), key=lambda t:-t[1])[:3]} (als (g/2−1, g\'/2−1)), lag-1-correlatie {corr(gs):+.3f}; priemen gemiddeld {sum(gp)/len(gp):.2f}, drukste {sorted(tp.items(), key=lambda t:-t[1])[:3]}, correlatie {corr(gp):+.3f}; de dalende diagonaal-structuur bij priemen (g + g\' ≈ 12, 18) is de 6-voorkeur, bij semipriemen is de kaart bijna een product van twee marginalen')

# k. opgerolde hoorn: straal ln m, hoek 2π·b/a
Sz = 1000; c0 = Sz / 2; img = Img(Sz, Sz); R0, R1 = math.log(15), math.log(mN); scr = (Sz / 2 - 10) / (R1 - R0)
for a, b, m, p, q in S:
    r = 10 + scr * (math.log(m) - R0); th = 2 * math.pi * b / a
    img.disc(c0 + r * math.cos(th), c0 - r * math.sin(th), 2.2, kleur(p))
for k in range(1, 5): img.ring(c0, c0, 10 + scr * (math.log(10 ** k) - R0), 1, (200, 200, 195)) if 15 <= 10 ** k <= mN else None
img.save(OUT + '19k_opgerold.png')
hoek = sorted(r[1] / r[0] for r in S)
W(f'k opgerold: hoek 2π·b/a, straal ln m; mediaan b/a {hoek[N//2]:.3f}, 10 % kleinste {hoek[N//10]:.3f}: bijna alles zit vlak vóór de volle cirkel (b/a → 1, p = 3-lijn: b/a = 1 − 3/a); de lijn p vast is een spiraalarm die naar b/a = 1 kruipt')

# l. kolomhistogram-raster (komeet van de hoorn en Goldbach)
Amax = A; G = {}; Gp = {}
for a, b, m, p, q in S:
    if a <= Amax: G[a] = G.get(a, 0) + 1
for i, p in enumerate(PR):
    if p > 2 * Amax: break
    for q in PR[i + 1:]:
        if p + q > 2 * Amax: break
        Gp[(p + q) // 2] = Gp.get((p + q) // 2, 0) + 1
Wd = 1000; cw = Wd // (Amax + 2); hmax = max(max(G.values()), max(Gp.values())); ph = 400; img = Img((Amax + 2) * cw, 2 * ph + 20)
for a in range(2, Amax + 1):
    c = (44, 160, 44) if a % 3 == 0 else ((200, 160, 40) if a % 5 == 0 else (42, 120, 214))
    h = int(ph * G.get(a, 0) / hmax); img.rect(a * cw, ph - h, a * cw + cw - 1, ph, c)
    h2 = int(ph * Gp.get(a, 0) / hmax); img.rect(a * cw, 2 * ph + 20 - h2, a * cw + cw - 1, 2 * ph + 20, c)
img.rect(0, ph + 8, (Amax + 2) * cw, ph + 10, (120, 120, 115))
img.save(OUT + '19l_komeet.png')
f3 = sum(G.get(a, 0) for a in range(20, Amax + 1) if a % 3 == 0) / max(1, len([a for a in range(20, Amax + 1) if a % 3 == 0]))
fn = sum(G.get(a, 0) for a in range(20, Amax + 1) if a % 3) / max(1, len([a for a in range(20, Amax + 1) if a % 3]))
W(f'l komeet: kolom a ≤ {Amax} (compleet binnen de 3000); 3 | a gemiddeld {f3:.2f} tegen {fn:.2f} ({f3/fn:.2f}×); onder: Goldbach-telling 2a = p + q (p<q oneven), zelfde banden — de hoorn-komeet is de Goldbach-komeet met de eis q − p ≥ 2 en zonder p = q')

# m. (ln m, log2(d+1)) met d = a − ⌈√m⌉
Sz = 1000; img = Img(Sz, 600); dmax = max(r[0] - math.ceil(math.sqrt(r[2])) for r in S); L2 = math.log2(dmax + 1)
for a, b, m, p, q in S:
    d = a - math.ceil(math.sqrt(m)); x = 20 + (Sz - 40) * (math.log(m) - R0) / (R1 - R0); y = 580 - 560 * math.log2(d + 1) / L2
    img.disc(x, y, 2.2, kleur(p))
img.save(OUT + '19m_fermat_d.png')
d0 = sum(1 for r in S if r[0] == math.ceil(math.sqrt(r[2])))
W(f'm Fermat-afstand d: d = 0 voor {d0} van {N} ({d0/N:.3f}; eerste-stap-wet 17.10), d_max = {dmax}; elke p-laag is een kromme d ≈ m/(2p) − √m: de hyperboolkosten groeien lineair in m per laag')

# n. laatste twee cijfers
rows = mN // 100 + 1; cw, rh = 10, 7; img = Img(100 * cw, rows * rh); bez = set()
for n in range(1, mN + 1, 2):
    x0 = (n % 100) * cw; y0 = (n // 100) * rh
    if n in PRS: img.rect(x0, y0, x0 + cw - 1, y0 + rh - 1, ZWART)
    elif n in SEMD: img.rect(x0, y0, x0 + cw - 1, y0 + rh - 1, kleur(SEMD[n][3])); bez.add(n % 100)
img.save(OUT + '19n_mod100.png')
W(f'n mod 100: semipriemen in {len(bez)} van de 50 oneven kolommen; kolommen …5 bevatten alleen 5·q ({sum(1 for r in S if r[3]==5)} stuks), priemen alleen in de 40 kolommen coprime met 10 (en 5 zelf)')
open('results/r30_02.txt', 'w').write('\n'.join(out) + '\n')
