"""32-39 De resttabel is té regelmatig: 48 restklassen mod 210 × 20 gatklassen.
N[a,c] = #{opeenvolgende priemen p ≡ a (mod 210) met gat in klasse c}, gat = p_{n+1}−p_n (klassen 2,4,…,38,≥40).
Het ruwe onafhankelijkheidsmodel geeft χ²/vg ≈ 1000 (de klasse-gat-correlatie, Lemke Oliver–Soundararajan 2016:
een gat is niet los van de klasse). Trekken we daar het wiel/Cramér-model af (kandidaatposities coprime met 210,
elk priem met kans ρ), dan zakt χ²/vg naar ~3 en worden de gestandaardiseerde residuen O(1). De kolomvariantie
loopt dan van ~0,4 (gat 2, stijf/onderdispersie) naar ~1,4 (gat ≥40): de HL-rigiditeit die de repo als
onderdispersie (χ²/vg 0,69) ziet. Priemen tot 10⁷."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); N = 10 ** 7
z = C.zeef(N); pr = [p for p in range(11, N + 1) if z[p]]
cls = [a for a in range(1, 210) if math.gcd(a, 210) == 1]; ci = {a: i for i, a in enumerate(cls)}
def gapcol(g): return 19 if g >= 40 else g // 2 - 1
T = [[0] * 20 for _ in range(48)]
for k in range(len(pr) - 1):
    T[ci[pr[k] % 210]][gapcol(pr[k + 1] - pr[k])] += 1
rs = [sum(r) for r in T]
meang = sum(pr[k + 1] - pr[k] for k in range(len(pr) - 1)) / (len(pr) - 1)
rho = (210 / 48) / meang
def cond(a):                                                       # wiel/Cramér conditionele gatverdeling vanuit klasse a
    P = [0.0] * 20; surv = 1.0
    for step in range(1, 210):
        pos = a + 2 * step
        if math.gcd(pos % 210, 210) == 1:
            g = 2 * step
            if g < 420: P[gapcol(g)] += surv * rho
            surv *= (1 - rho)
    s = sum(P); return [x / s for x in P] if s > 0 else P

# ---- residuen + controlemeting ----
U = [[0.0] * 20 for _ in range(48)]; chi = 0.0; dof = 0
chi_indep = 0.0; di = 0; tot = sum(rs); csum = [sum(T[i][c] for i in range(48)) for c in range(20)]
for i, a in enumerate(cls):
    pc = cond(a)
    for c in range(20):
        E = rs[i] * pc[c]
        if E >= 5: U[i][c] = (T[i][c] - E) / math.sqrt(E); chi += U[i][c] ** 2; dof += 1
        Ei = rs[i] * csum[c] / tot
        if Ei >= 5: chi_indep += (T[i][c] - Ei) ** 2 / Ei; di += 1
print(f'{len(pr)} priemen; χ²/vg onafhankelijk = {chi_indep/di:.1f} (de klasse-gat-correlatie)')
print(f'χ²/vg na wiel/Cramér-model = {chi/dof:.2f} (repo 0,69; resterende onderdispersie)')
colvar = []
for c in range(20):
    col = [U[i][c] for i in range(48) if U[i][c] != 0]
    v = (sum((x - sum(col) / len(col)) ** 2 for x in col) / len(col)) if col else 0
    colvar.append(v)
print('kolomvariantie gat 2,4,6…: ' + ', '.join(f'{colvar[c]:.2f}' for c in range(0, 20, 3)))

# ---- beeld ----
def kl(u):                                                         # diverging blauw–wit–rood, clip ±3
    t = max(-1.0, min(1.0, u / 3.0))
    if t >= 0: return (255, int(255 - t * 175), int(255 - t * 175))
    t = -t; return (int(255 - t * 175), int(255 - t * 120), 255)
def heat(img, box, kader_cols=None):
    A = Paneel(img, *box, -0.5, 19.5, -0.5, 47.5)
    for i in range(48):
        for c in range(20):
            if U[i][c] != 0 or True: A.vak(c - 0.5, (47 - i) - 0.5, 1, 1, kl(U[i][c]))
    if kader_cols: A.kader(kader_cols[0] - 0.5, kader_cols[1] + 0.5, -0.5, 47.5)
    A.rand(); return A
def varcurve(img, box):
    A = Paneel(img, *box, -0.5, 19.5, 0, 1.6); A.yas(0.4)
    A.lijn(-0.5, 1.0, 19.5, 1.0, (180, 180, 180))                  # 'onafhankelijk = 1'
    A.kromme(list(range(20)), colvar, (31, 119, 180), 2)
    for c in range(20): A.stip(c, colvar[c], 3, (200, 40, 40))
    for c in range(0, 20, 2):
        A.tekst(c - 0.3, -0.05, ('40' if c == 19 else 2 * (c + 1)), (90, 90, 90), 2)
    A.rand(); return A

img = C.Img(900, 900)
heat(img, (60, 20, 620, 880), kader_cols=(0, 3))
varcurve(img, (650, 20, 880, 880))
img.save(C.OUT + '3239_resttabel_uit.png')

img = C.Img(900, 900)
A = Paneel(img, 70, 60, 880, 470, -0.5, 19.5, 0, 1.6); A.yas(0.4); A.xas(1.0, label=False)
A.lijn(-0.5, 1.0, 19.5, 1.0, (180, 180, 180)); A.kromme(list(range(20)), colvar, (31, 119, 180), 2)
for c in range(20):
    A.stip(c, colvar[c], 5, (200, 40, 40)); A.tekst(c - 0.3, -0.07, ('40' if c == 19 else 2 * (c + 1)), (90, 90, 90), 2)
A.rand()
heat(img, (70, 500, 880, 880))
img.save(C.OUT + '3239_resttabel_in.png')
print('tijd', round(time.time() - t0, 1), 's')
