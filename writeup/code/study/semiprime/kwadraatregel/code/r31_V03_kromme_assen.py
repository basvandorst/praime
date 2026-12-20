"""31V03: dezelfde telvariantie in vier coördinaatstelsels. Tellingen in een vaste verzameling cellen zijn coördinaatonafhankelijk;
wat verandert is de familie gebieden die 'rond' of 'vierkant' heet: (A) schijven in (a,b), (B) vierkanten in (p,q),
(C) schijven in (u,v) = (b²,a²) [in (a,b) ellipsen met halve assen ρ/2a × ρ/2b, dus verticaal gerekt langs de kolommen a = const
= Goldbach-lijnen p+q = 2a], (D) vierkanten in (ln p, ln q) [in (p,q) rechthoeken p-interval × q-interval met q-zijde q/p maal langer].
Alle gebieden niet-overlappend betegeld met 8 toevallige verschuivingen per grootte, geheel in het veld; verwachting E = Σ ρ (HL-model);
gebieden van alle groottes per familie samengevoegd en gebinned op E, Fano F = Σ(N−E)²/ΣE per bin (Poisson 1).
Torquato–Stillinger 2003: de getalvariantie hangt bij anisotrope puntprocessen af van de vorm van het venster."""
import sys, math, time, random
sys.path.insert(0, 'code'); rnd = random.Random(31)
import r31_common as C, r31_V_dicht as D
from r31_paneel import Paneel
T0 = time.time(); print(D.info())
def geldig(cl): return len(cl) > 0 and all(D.in_veld(c) for c in cl)
def fam_A():
    out = []
    for R in range(2, 15):
        s = 2 * R + 1
        for _ in range(8):
            o = (rnd.randrange(s), rnd.randrange(s))
            for a0 in range(o[0], 301, s):
                for b0 in range(o[1], 301, s):
                    cl = D.schijfcellen(a0, b0, R)
                    if geldig(cl): out.append(cl)
    return out
def fam_B():
    out = []
    for L in range(4, 31, 2):
        for _ in range(8):
            o = (rnd.randrange(L), rnd.randrange(L))
            for p0 in range(o[0], 140, L):
                for q0 in range(o[1], 600, L):
                    if p0 >= 3 and q0 >= p0 + L and (p0 + L - 1) * (q0 + L - 1) <= C.mN:
                        out.append([((p + q) // 2, (q - p) // 2) for p in range(p0, p0 + L) for q in range(q0, q0 + L) if (p + q) % 2 == 0])
    return out
def fam_C():
    out = []
    for rho in (60, 90, 130, 190, 280, 400, 580, 850, 1200, 1700):
        s = 2 * rho + 1
        for _ in range(8):
            o = (rnd.randrange(s), rnd.randrange(s))
            for u0 in range(o[0], 20000, s):
                for v0 in range(o[1], 70000, s):
                    if v0 < u0 or v0 - u0 > C.mN + s: continue
                    cl = []
                    for b in range(int(math.sqrt(max(0, u0 - rho))), int(math.sqrt(u0 + rho)) + 1):
                        for a in range(int(math.sqrt(max(0, v0 - rho))), int(math.sqrt(v0 + rho)) + 1):
                            if (b * b - u0) ** 2 + (a * a - v0) ** 2 <= rho * rho: cl.append((a, b))
                    if geldig(cl): out.append(cl)
    return out
def fam_D():
    out = []
    for lam in (0.12, 0.17, 0.24, 0.34, 0.48, 0.68, 0.96):
        for _ in range(8):
            o = (rnd.random() * lam, rnd.random() * lam)
            x0 = math.log(3) + o[0] - lam
            while x0 < math.log(140):
                y0 = x0 + o[1]
                while y0 < math.log(5300):
                    pa, pb = math.ceil(math.exp(x0)), math.ceil(math.exp(x0 + lam)) - 1; qa, qb = math.ceil(math.exp(y0)), math.ceil(math.exp(y0 + lam)) - 1
                    if pa >= 3 and qa > pb and pb * qb <= C.mN:
                        cl = [((p + q) // 2, (q - p) // 2) for p in range(pa, pb + 1) for q in range(qa, qb + 1) if (p + q) % 2 == 0]
                        if geldig(cl): out.append(cl)
                    y0 += lam
                x0 += lam
    return out
FAM = [('A schijf (a,b)', fam_A, (214, 39, 40)), ('B vierkant (p,q)', fam_B, (31, 119, 180)),
       ('C schijf (b²,a²)', fam_C, (44, 160, 44)), ('D vierkant (ln p, ln q)', fam_D, (255, 127, 14))]
BINS = [0.5, 1, 2, 4, 8, 16, 32, 64, 128]
RES = {}
print('familie                 gebieden  F(alles)  F per E-bin (0,5-1, 1-2, 2-4, 4-8, 8-16, 16-32, 32-64, 64-128)   gem. rek a/b-zijden')
for naam, fn, kl in FAM:
    gb = fn(); rij = []
    for cl in gb:
        n, e = D.tel(cl, D.rho)
        if e > 0: rij.append((n, e, cl))
    Fb = []
    for i in range(len(BINS) - 1):
        sel = [(n, e) for n, e, cl in rij if BINS[i] <= e < BINS[i + 1]]
        Fb.append((sum((n - e) ** 2 for n, e in sel) / sum(e for n, e in sel), len(sel)) if len(sel) >= 5 else (float('nan'), len(sel)))
    F = sum((n - e) ** 2 for n, e, cl in rij) / sum(e for n, e, cl in rij)
    # vormmaat: verhouding b-spreiding / a-spreiding van de cellen (gemiddeld)
    rek = sum((max(b for a, b in cl) - min(b for a, b in cl) + 1) / (max(a for a, b in cl) - min(a for a, b in cl) + 1) for n, e, cl in rij) / len(rij)
    RES[naam] = (F, Fb, kl, rij, rek)
    print(f'{naam:24s} {len(rij):6d}   {F:5.2f}    ' + ' '.join(f'{f:4.2f}({k})' if f == f else f' -- ({k})' for f, k in Fb) + f'   {rek:4.2f}')
# controle: dezelfde cellen → dezelfde telling, welk stelsel ook: schijf R=6 om (70,25) als celverzameling
cl = D.schijfcellen(70, 25, 6); n, e = D.tel(cl, D.rho)
print(f'controle coördinaatonafhankelijkheid: de 113 cellen van schijf R = 6 om (70,25) tellen N = {n}, E = {e:.1f}, in welke coördinaten men ze ook beschrijft')
# ---------------------------------------------------------------- beelden
W, H = 900, 900; img = C.Img(W, H, C.WIT); ZW = C.ZWART; GR = (120, 120, 120)
P1 = Paneel(img, 50, 30, 880, 420, math.log(0.5), math.log(128), 0, 5.0); P1.rand()
for e in BINS: P1.lijn(math.log(e), 0, math.log(e), 5, C.RASTER); P1.tekstpx(int((math.log(e) - math.log(0.5)) * P1.sx) + 2, 372, f'{e:g}', ZW, 2)
P1.yas(1); P1.lijn(math.log(0.5), 1, math.log(128), 1, GR, 2)
mid = [math.log(math.sqrt(BINS[i] * BINS[i + 1])) for i in range(len(BINS) - 1)]
for k, (naam, (F, Fb, kl, rij, rek)) in enumerate(RES.items()):
    xs = [x for x, (f, m) in zip(mid, Fb) if f == f]; ys = [min(f, 5) for f, m in Fb if f == f]
    P1.kromme(xs, ys, kl, 2)
    for x, y in zip(xs, ys): P1.stip(x, y, 4, kl)
    P1.tekstpx(60 + 200 * k, 8, f'{F:.2f}', kl, 2)
# veld met de vier vormen rond (70,25) bij E ≈ 10
def vormen():
    out = {}
    out['A'] = D.schijfcellen(62, 22, 6)                                                                   # E ≈ 12
    out['B'] = [((p + q) // 2, (q - p) // 2) for p in range(48, 64) for q in range(92, 108) if (p + q) % 2 == 0]   # 16×16 om p=56, q=100 → (78,22)
    out['C'] = [(a, b) for b in range(5, 50) for a in range(80, 110) if (b * b - 22 * 22) ** 2 + (a * a - 94 * 94) ** 2 <= 480 ** 2]  # ρ=480 om (94,22)
    out['D'] = [((p + q) // 2, (q - p) // 2) for p in range(36, 46) for q in range(102, 131) if (p + q) % 2 == 0]  # λ=0,25 om p=40, q=116 → (78,38)
    return out
VM = vormen()
def veld(P, fijn):
    for k, (naam, fn, kl) in zip('ABCD', FAM):
        licht = tuple(int(255 - (255 - c) * 0.35) for c in kl)
        for a, b in VM[k]: P.vak(a - .5, b - .5, 1, 1, licht)
    if fijn:
        for a in range(int(P.x0), int(P.x1) + 1):
            for b in range(int(P.y0), int(P.y1) + 1):
                if D.toegestaan(a, b): P.stip(a, b, 1.5, (190, 190, 185))
    for a, b, m, p, q in C.S:
        if P.binnen(a, b): P.stip(a, b, 3.5 if fijn else 1.6, ZW if fijn else C.kleur(p))
    for k, (naam, fn, kl) in zip('ABCD', FAM):
        cl = VM[k]; n, e = D.tel(cl, D.rho)
        S_ = set(cl)
        for a, b in cl:                                    # rand van de vorm
            for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                if (a + da, b + db) not in S_:
                    if da: P.lijn(a + da * .5, b - .5, a + da * .5, b + .5, kl, 2)
                    else: P.lijn(a - .5, b + db * .5, a + .5, b + db * .5, kl, 2)
        if fijn:
            xa = max(a for a, b in cl); ya = max(b for a, b in cl)
            P.tekst(xa + 1, ya, f'{n}', kl, 3); P.tekst(xa + 1, ya - 2.5, f'{e:.1f}', kl, 2)
P2 = Paneel(img, 50, 450, 880, 890, 0, 160, 0, 85); P2.rand(); veld(P2, False); P2.xas(20); P2.yas(20)
ZOOM = (52, 108, 4, 60); P2.kader(*ZOOM)
img.save(C.OUT + '31V03_kromme_assen_uit.png')
img2 = C.Img(900, 900, C.WIT); P = Paneel(img2, 0, 0, 900, 900, *ZOOM); veld(P, True); P.xas(10); P.yas(10)
img2.save(C.OUT + '31V03_kromme_assen_in.png')
print('klaar', round(time.time() - T0, 1), 's')
