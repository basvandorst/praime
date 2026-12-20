"""32-32 Echo-wet en D(δ): twee krommen uit de expliciete formule met hoeken op priemmachten.
Echo (boven): de correlatie ⟨E(ax)E(x)/x⟩ = Σ_ρ a^ρ/(ρ(1−ρ)) = G(a) − ln2π + T(a) (E = ψ−x), met een
knik op elke priemmacht a = n (hellingssprong Λ(n)/n) en níet op 6, 10, 12. Priemzijde en nulpuntzijde
2√a Σ_γ cos(γ ln a)/(¼+γ²) vallen samen. D(δ) (onder): de variantiefunctie van ψ in korte intervallen,
D(δ) = ln(1/δ) − γ − ln2π + 2ln(1+δ) + ((2+δ)/δ)ln(1+δ/2) voor 0<δ≤1, minimum 0,15943 bij δ = 0,74032.
Goldston–Montgomery / Montgomery–Soundararajan; gesloten vormen door de repo bewezen."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
import r32_lfunc as Lf
import r31_zeta as RZ
from r31_paneel import Paneel
t0 = time.time(); G = Lf.GAMMA; L2P = math.log(2 * math.pi)
Lam = Lf.mangoldt(16)
def echo(a):                                                       # priemzijde = G(a) − ln2π + T(a)
    k = int(a); s = sum(Lam[n] / n for n in range(2, k + 1)); psi = sum(Lam[n] for n in range(2, k + 1))
    return a * s - psi - a * math.log(a) + (1 + G) * a - L2P + Lf.T_triv(a)
gam = RZ.nulpunten(tmax=500.0, stap=0.05)
def echo_nul(a): return sum(2 * math.sqrt(a) * math.cos(g * math.log(a)) / (0.25 + g * g) for g in gam)
def D(d): return math.log(1 / d) - G - L2P + 2 * math.log(1 + d) + ((2 + d) / d) * math.log(1 + d / 2)

# ---- controlemeting: hellingssprongen = Λ(n)/n; D-minimum ----
h = 1e-5
for n in (2, 3, 4, 5, 7):
    sprong = (echo(n + h) - echo(n)) / h - (echo(n) - echo(n - h)) / h
    print(f'knik a={n}: gemeten hellingssprong {sprong:+.4f}  Λ(n)/n = {Lam[n]/n:+.4f}')
dmin = min((D(0.5 + 0.0001 * i), 0.5 + 0.0001 * i) for i in range(6000))
print(f'D-minimum {dmin[0]:.5f} bij δ={dmin[1]:.5f} (repo 0,15943 bij 0,74032); D(1)={D(1):.5f} = ln(27/4π)−γ')
print(f'echo: a=2 {echo(2):+.4f}  a=3 {echo(3):+.4f} (min)  a=4 {echo(4):+.4f}  a=6 {echo(6):+.4f}  (vorm ↔ repo −0,375/−0,454/−0,046/+0,291, maar andere normering)')

# ---- beeld ----
RED = (200, 40, 40); BLK = C.ZWART; BLU = (31, 119, 180); GRN = (44, 160, 44)
PK = []                                                            # priemmachten 2..12
for p in (2, 3, 5, 7, 11):
    q = p
    while q <= 12: PK.append(q); q *= p
def echopaneel(img, box, a0, a1, zoom=False):
    A = Paneel(img, *box, a0, a1, -0.05, 0.045)
    A.yas(0.02); A.xas(1.0, label=True); A.lijn(a0, 0, a1, 0, (210, 210, 205))
    for v in PK:
        if a0 <= v <= a1: A.lijn(v, -0.05, v, 0.045, (230, 215, 215))
    na = 900; xs = [a0 + (a1 - a0) * i / na for i in range(na + 1)]
    A.kromme(xs, [echo_nul(a) for a in xs], BLU, 1)               # nulpuntzijde
    A.kromme(xs, [echo(a) for a in xs], BLK, 2)                   # priemzijde
    for v in PK:
        if a0 <= v <= a1: A.stip(v, echo(v), 3 if zoom else 2, RED)
    A.rand(); return A
def Dpaneel(img, box, d0, d1, logx):
    if logx:
        A = Paneel(img, *box, math.log10(d0), math.log10(d1), 0.1, 2.6)
        xs = [math.log10(d0) + (math.log10(d1) - math.log10(d0)) * i / 900 for i in range(901)]
        A.kromme(xs, [D(10 ** x) for x in xs], GRN, 2); A.xas(1.0, label=True)
    else:
        A = Paneel(img, *box, d0, d1, 0.15, 0.30)
        xs = [d0 + (d1 - d0) * i / 900 for i in range(901)]
        A.kromme(xs, [D(x) for x in xs], GRN, 2); A.xas(0.1, label=True)
        A.stip(dmin[1], dmin[0], 5, RED); A.lijn(d0, dmin[0], d1, dmin[0], (230, 215, 215))
    A.yas(0.5 if logx else 0.05); A.rand(); return A

# uit
img = C.Img(900, 900)
A = echopaneel(img, (60, 20, 880, 430), 1, 12); A.kader(1.5, 5.5, -0.05, 0.045)
B = Dpaneel(img, (60, 470, 880, 880), 0.02, 1.0, True); B.kader(math.log10(0.3), 0.0, 0.1, 2.6)
img.save(C.OUT + '3232_echo_uit.png')
# in
img = C.Img(900, 900)
A = echopaneel(img, (60, 20, 880, 430), 1.5, 5.5, zoom=True)
B = Dpaneel(img, (60, 470, 880, 880), 0.3, 1.0, False)
img.save(C.OUT + '3232_echo_in.png')
print('tijd', round(time.time() - t0, 1), 's')
