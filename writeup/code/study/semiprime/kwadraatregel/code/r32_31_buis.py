"""32-31 Buis-criterium: de genormeerde priemrest ligt in een vaste buis van halve breedte C = 2+γ−ln4π.
Ingham (1932) / expliciete formule: G(y) = Σ_{n≤y} Λ(n)(y/n−1) − y ln y + (1+γ)y voldoet exact aan
G(y) − ln2π + T(y) = Σ_ρ y^ρ/(ρ(1−ρ)) met T(y) = Σ_k y^{−2k}/(2k(2k+1)) (triviale nulpunten).
Onder RH is |rechterlid| ≤ C√y, C = 2+γ−ln4π = 0,0461914, gelijkheid bij y = 1.
Priemen tot 10⁶ vullen slechts ~0,53 van de buis; χ₃ en χ₄ hebben hun eigen (bredere) buis uit hun L-nulpunten."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
import r32_lfunc as Lf
from r31_paneel import Paneel
t0 = time.time(); G = Lf.GAMMA; NY = 10 ** 6
CZ = 2 + G - math.log(4 * math.pi)                                  # 0,0461914

# ---- priemzijde: G(y) over log-geschaalde steekproef ----
Lam = Lf.mangoldt(NY)
NS = 4000; lymax = math.log(NY)
ys = [math.exp(lymax * i / (NS - 1)) for i in range(NS)]
psi = 0.0; psiN = 0.0; n = 1; prime_curve = []
for y in ys:
    k = int(y)
    while n <= k:
        psi += Lam[n]; psiN += Lam[n] / n; n += 1
    Gy = (1 + G) if y < 1.0000001 else y * psiN - psi - y * math.log(y) + (1 + G) * y
    ratio = (Gy - math.log(2 * math.pi) + Lf.T_triv(y)) / math.sqrt(y)
    prime_curve.append((math.log(y) if y > 1 else 0.0, ratio))
vul = max(abs(r) for (x, r) in prime_curve if math.exp(x) >= 2) / CZ
print(f'C (zeta) = 2+γ−ln4π = {CZ:.7f}; vulgraad priemen tot 1e6 = {vul:.3f} (repo 0,53)')

# ---- nulpuntzijde: C_χ = Σ_γ 2/(¼+γ²), S_χ(y)/√y = Σ_γ 2cos(γ ln y)/(¼+γ²) ----
def Lnul(chi, q, tmax, stap=0.08):
    Z, a, eps = Lf.Z_chi_maker(chi, q)
    gam = []; t = 1.0; z = Z(t)[0]
    while t < tmax:
        t2 = t + stap; z2 = Z(t2)[0]
        if z * z2 < 0:
            lo, hi, fl = t, t2, z
            for _ in range(30):
                m = (lo + hi) / 2; fm = Z(m)[0]
                if fl * fm <= 0: hi = m
                else: lo, fl = m, fm
            gam.append((lo + hi) / 2)
        t, z = t2, z2
    return gam
import r31_zeta as RZ
gam_z = RZ.nulpunten(tmax=500.0, stap=0.05)
Cz_nul = sum(2 / (0.25 + g * g) for g in gam_z)
ks3 = [k for k in Lf.karakters(3) if k[1]][0][0]
ks4 = [k for k in Lf.karakters(4) if k[1]][0][0]
g3 = Lnul(ks3, 3, 300.0); g4 = Lnul(ks4, 4, 300.0)
C3R, C4R = 0.1132, 0.1556                                           # exacte buisconstanten uit de repo
C3 = sum(2 / (0.25 + g * g) for g in g3); C4 = sum(2 / (0.25 + g * g) for g in g4)
# de partiële nulpuntsom nadert C van onderen (staart Σ_{γ>T} 2/γ² ~ (1/π)ln(T)/T), traag maar monotoon
print(f'C uit nulpunten (partieel, nadert van onder): zeta {Cz_nul:.5f}→{CZ:.5f}; χ₃ {C3:.4f}→{C3R} ({len(g3)} nulp); χ₄ {C4:.4f}→{C4R} ({len(g4)} nulp)')
def Sover(gam, x):                                                  # S_χ(y)/√y bij ln y = x
    return sum(2 * math.cos(g * x) / (0.25 + g * g) for g in gam)

# ---- beeld ----
COL_Z = C.ZWART; COL3 = (44, 160, 44); COL4 = (31, 119, 180); RED = (200, 40, 40)
def rooster(A, c=C.RASTER):
    A.lijn(A.x0, 0, A.x1, 0, (210, 210, 205))
def buis(A, Cval, col):
    A.lijn(A.x0, Cval, A.x1, Cval, col); A.lijn(A.x0, -Cval, A.x1, -Cval, col)

img = C.Img(900, 900)
A = Paneel(img, 60, 30, 880, 880, 0, lymax, -0.17, 0.17)
A.yas(0.05); A.xas(2.0, label=True)
rooster(A)
# chi-buizen (nulpuntzijde) licht op de achtergrond
xs = [lymax * i / 600 for i in range(601)]
buis(A, C4R, COL4); A.kromme(xs, [Sover(g4, x) for x in xs], COL4, 1)
buis(A, C3R, COL3); A.kromme(xs, [Sover(g3, x) for x in xs], COL3, 1)
# zeta: priemzijde (zwart) + muren
buis(A, CZ, RED)
A.kromme([x for (x, r) in prime_curve], [r for (x, r) in prime_curve], COL_Z, 1)
A.rand()
A.kader(0, math.log(100), -0.17, 0.17)                             # zoomvenster y < 100
img.save(C.OUT + '3231_buis_uit.png')

# ---- in: zoom y < 100, kinks op priemmachten ----
img = C.Img(900, 900)
B = Paneel(img, 60, 30, 880, 880, 0, math.log(100), -0.02, 0.055)
B.yas(0.02); B.xas(1.0, label=True); rooster(B)
buis(B, CZ, RED)
# verticale tikken op ln(p^k)
pk = []
for p in C.priemen(100):
    q = p
    while q <= 100: pk.append(q); q *= p
for v in pk:
    B.lijn(math.log(v), -0.02, math.log(v), 0.055, (225, 220, 200))
sub = [(x, r) for (x, r) in prime_curve if x <= math.log(100)]
B.kromme([x for (x, r) in sub], [r for (x, r) in sub], COL_Z, 2)
B.stip(0.0, CZ, 4, RED)                                            # gelijkheid bij y = 1
B.rand()
img.save(C.OUT + '3231_buis_in.png')
print('tijd', round(time.time() - t0, 1), 's')
