"""31V01: telvariantie in niet-overlappende schijven van het (a,b)-veld, netjes.
Voor R = 2…20: schijven op een rooster met steek 2R+1 (niet-overlappend), 12 toevallige roosterverschuivingen (een regelmatig
3×3-subrooster bleek fout: bij 2R+1 ≡ 0 mod 3 liggen alle middelpunten dan op dezelfde p-restklasse mod 3 → c_R = 1,2 bij R = 4);
alleen schijven die geheel in het veld liggen (b ≥ 1, p ≥ 3, pq ≤ m_N). Verwachting per schijf E = Σ_cellen ρ (HL-model,
r31_V_dicht; gekalibreerd op de bulk) en ter controle het kernelmodel (box ±7 van het veld zelf).
Meting: σ²(R) = ⟨(N−E)²⟩ tegen R (log-log; Poisson: σ² = ⟨N⟩ ∝ R², θ = 2; hyperuniform (Torquato–Stillinger 2003): θ < 2)
en Fano-factor F = Σ(N−E)²/ΣE per verschuiving (Poisson 1)."""
import sys, math, time, random
sys.path.insert(0, 'code'); rnd = random.Random(31)
import r31_common as C, r31_V_dicht as D
from r31_paneel import Paneel
T0 = time.time()
print(D.info())
K = D.Kernel(7)
def schijven(R, off):
    s = 2 * R + 1; out = []
    for a0 in range(off[0], 301, s):
        for b0 in range(off[1], 301, s):
            cl = D.schijfcellen(a0, b0, R)
            if all(D.in_veld(c) for c in cl): out.append((a0, b0, cl))
    return out
RES = {}
print(' R  schijven/versch.  <N>    c_R    F(HL)  ±sd    F(c_R)  F(kernel)   σ²')
for R in range(2, 21):
    s = 2 * R + 1; offs = [(rnd.randrange(s), rnd.randrange(s)) for _ in range(12)]     # 12 toevallige verschuivingen
    Fs, Fk, Fc, alle = [], [], [], []
    for off in offs:
        rij = [(D.tel(cl, D.rho), D.tel(cl, K.rho)[1]) for a0, b0, cl in schijven(R, off)]
        if len(rij) < 2: continue
        sN = sum(n for (n, e), ek in rij); sE = sum(e for (n, e), ek in rij); cR = sN / sE
        Fs.append(sum((n - e) ** 2 for (n, e), ek in rij) / sE)
        Fc.append(sum((n - cR * e) ** 2 for (n, e), ek in rij) / (cR * sE))
        Fk.append(sum((n - ek) ** 2 for (n, e), ek in rij) / sum(ek for (n, e), ek in rij))
        alle += [(n, e, cR) for (n, e), ek in rij]
    if not alle: continue
    m = len(Fs); F = sum(Fs) / m; sd = math.sqrt(sum((x - F) ** 2 for x in Fs) / (m - 1)) if m > 1 else 0
    Nm = sum(n for n, e, c in alle) / len(alle); s2 = sum((n - e) ** 2 for n, e, c in alle) / len(alle)
    cR = sum(n for n, e, c in alle) / sum(e for n, e, c in alle)
    RES[R] = dict(n=len(alle) / m, N=Nm, F=F, sd=sd, Fc=sum(Fc) / m, Fk=sum(Fk) / m, s2=s2, cR=cR)
    print(f'{R:2d}  {len(alle) / m:6.1f}       {Nm:6.1f}  {cR:5.3f}  {F:5.2f}  {sd:5.2f}   {sum(Fc) / m:5.2f}   {sum(Fk) / m:5.2f}    {s2:7.1f}')
Rs = sorted(RES)
def theta(sel): return D.slope([math.log(R) for R in sel], [math.log(RES[R]['s2']) for R in sel])
th_all = theta(Rs); th_12 = theta([R for R in Rs if R <= 12]); thN = D.slope([math.log(R) for R in Rs], [math.log(RES[R]['N']) for R in Rs])
Fgem = sum(RES[R]['F'] for R in Rs) / len(Rs); Fgem12 = sum(RES[R]['F'] for R in Rs if R <= 12) / len([R for R in Rs if R <= 12])
print(f'σ² ~ R^θ: θ = {th_all:.2f} (R = 2…20), {th_12:.2f} (R ≤ 12); ⟨N⟩ ~ R^{thN:.2f}; gemiddelde Fano F(HL) = {Fgem:.2f} (R ≤ 12: {Fgem12:.2f}); '
      f'F(kernel) gemiddeld {sum(RES[R]["Fk"] for R in Rs) / len(Rs):.2f} (gedeflateerd voor R ≳ 7)')
# ---------------------------------------------------------------- beelden
W, H = 900, 900; img = C.Img(W, H, C.WIT)
RO = (214, 39, 40); BL = (31, 119, 180); GR = (120, 120, 120); OR = (255, 127, 14)
# paneel 1: log-log σ² en <N> tegen R
lx0, lx1 = math.log(1.8), math.log(22); ly0, ly1 = math.log(0.5), math.log(600)
P1 = Paneel(img, 50, 30, 450, 430, lx0, lx1, ly0, ly1); P1.rand()
for R in (2, 3, 5, 10, 20): P1.lijn(math.log(R), ly0, math.log(R), ly1, C.RASTER); P1.tekstpx(int((math.log(R) - lx0) * P1.sx) - 3, 405, str(R), C.ZWART, 2)
for yv in (1, 3, 10, 30, 100, 300): P1.lijn(lx0, math.log(yv), lx1, math.log(yv), C.RASTER); P1.tekstpx(3, int((ly1 - math.log(yv)) * P1.sy) - 4, str(yv), C.ZWART, 2)
for R in Rs:                                                  # Poisson-referentie: σ² = <N>
    P1.stip(math.log(R), math.log(RES[R]['N']), 3, GR)
P1.kromme([math.log(R) for R in Rs], [math.log(RES[R]['N']) for R in Rs], GR)
P1.kromme([math.log(R) for R in Rs], [math.log(RES[R]['s2']) for R in Rs], RO)
for R in Rs: P1.stip(math.log(R), math.log(RES[R]['s2']), 4, RO)
# fitlijn
b0 = sum(math.log(RES[R]['s2']) for R in Rs) / len(Rs) - th_all * sum(math.log(R) for R in Rs) / len(Rs)
P1.lijn(math.log(2), b0 + th_all * math.log(2), math.log(20), b0 + th_all * math.log(20), (240, 150, 150))
P1.tekstpx(60, 8, f'{th_all:.2f}', RO, 2); P1.tekstpx(120, 8, '2.00', GR, 2)
# paneel 2: Fano tegen R
P2 = Paneel(img, 480, 30, 880, 430, 1.5, 20.5, 0, 2.0); P2.rand()
P2.xas(5); P2.yas(0.5)
P2.lijn(1.5, 1, 20.5, 1, GR, 2); P2.lijn(1.5, 0.5, 20.5, 0.5, (190, 190, 190))
for R in Rs:
    r = RES[R]; P2.lijn(R, max(0, r['F'] - r['sd']), R, min(2, r['F'] + r['sd']), (240, 170, 170))
P2.kromme(Rs, [RES[R]['Fk'] for R in Rs], BL)
P2.kromme(Rs, [RES[R]['F'] for R in Rs], RO)
for R in Rs: P2.stip(R, RES[R]['F'], 4, RO); P2.stip(R, RES[R]['Fk'], 3, BL)
# paneel 3: veld met schijven R = 6 (verschuiving 0), kleur naar (N−E)/√E
R0 = 6; sch = schijven(R0, (0, 0))
def kleurz(z):
    t = max(-1.0, min(1.0, z / 3))
    return (int(255 - 100 * max(0, -t)), int(255 - 180 * abs(t)), int(255 - 100 * max(0, t))) if t < 0 else (255, int(255 - 160 * t), int(255 - 200 * t))
def veld(P, fijn):
    for a0, b0, cl in sch:
        n, e = D.tel(cl, D.rho); z = (n - e) / math.sqrt(e)
        kl = kleurz(z)
        for a, b in cl: P.vak(a - .5, b - .5, 1, 1, kl)
    if fijn:
        for a in range(int(P.x0), int(P.x1) + 1):
            for b in range(int(P.y0), int(P.y1) + 1):
                if D.toegestaan(a, b): P.stip(a, b, 1.5, (205, 205, 200))
    for a, b, m, p, q in C.S:
        if P.binnen(a, b): P.stip(a, b, 3.5 if fijn else 1.6, C.ZWART if fijn else C.kleur(p))
    for a0, b0, cl in sch:
        if P.binnen(a0, b0):
            n, e = D.tel(cl, D.rho)
            if fijn: P.tekst(a0 - 1.2, b0 + 1.6, str(n), RO, 3); P.tekst(a0 - 1.2, b0 - 0.6, f'{e:.1f}', BL, 2)
            else: P.tekst(a0 - 1, b0 + 1.2, str(n), C.ZWART, 1)
P3 = Paneel(img, 50, 460, 880, 890, 0, 250, 0, 130); P3.rand(); P3.xas(50); P3.yas(50)
veld(P3, False); ZOOM = (40, 92, 10, 62); P3.kader(*ZOOM)
img.save(C.OUT + '31V01_schijfvariantie_uit.png')
img2 = C.Img(W, H, C.WIT); P = Paneel(img2, 0, 0, W, H, *ZOOM); veld(P, True); P.xas(10); P.yas(10)
img2.save(C.OUT + '31V01_schijfvariantie_in.png')
print('klaar', round(time.time() - T0, 1), 's')
