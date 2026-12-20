"""31-10 von Mangoldt-balkenraster (von Mangoldt 1895, Chebyshev 1852): elk n ≤ 15 689 op (ln n, Ω(n)); in rij Ω = k
een grijze balk met hoogte Λ(n) = ln p als n = p^k, anders een tikje (lijstgetallen pq in de kleur van p, overige
Ω = k in lichtgrijs). De priemmachten van één p liggen op een straal door de oorsprong: de "ladder" van 2, 4, 8, 16, …
Plan sprak van "rij per n ≤ 400, kolom per k"; hier is k = Ω(n) de rij en ln n de kolom, zodat de ladders rechte lijnen zijn."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time(); mN = C.mN; LN = math.log(mN)
Lam = [0.0] * (mN + 1); Om = [0] * (mN + 1)
for n in range(2, mN + 1):
    p = C.spf[n]; m = n; k = 0
    while m % p == 0: m //= p; k += 1
    Om[n] = k + (Om[m] if m > 1 else 0)
    if m == 1: Lam[n] = math.log(p)
def psi(x): return sum(Lam[2:x + 1])
def theta(x): return sum(Lam[p] for p in range(2, x + 1) if C.spf[p] == p)
for x in (400, mN):
    ps, th = psi(x), theta(x); print(f'psi({x}) = {ps:.2f} (psi/x = {ps/x:.4f}), theta({x}) = {th:.2f}; aandeel priemmachten k ≥ 2: {(ps-th)/ps:.4f} (≈ 1/√x·… : √x/x = {1/math.sqrt(x):.4f})')
rij = {}
for n in range(2, 401): rij[Om[n]] = rij.get(Om[n], 0) + 1
lijst400 = sum(1 for r in C.S if r[2] <= 400); kw = sum(1 for n in range(2, 401) if Lam[n] > 0 and C.spf[n] != n)
print('n ≤ 400 per rij Ω:', dict(sorted(rij.items())), f'; rij 2 bevat {lijst400} lijstgetallen, {kw} priemmachten p^k (k≥2) in alle rijen samen')
GRIJS = (110, 110, 110); LGRIJS = (205, 205, 200); LADDER = {2: (120, 90, 170), 3: C.KLEUR[3], 5: C.KLEUR[5], 7: C.KLEUR[7]}
def teken(img, box, uit):
    ua, ub, ka, kb = box
    A = Paneel(img, 0, 0, 900, 900, ua, ub, ka - 0.05, kb + 1.0)
    for k in range(int(ka), int(kb) + 1): A.lijn(ua, k, ub, k, C.RASTER); A.tekst(ua + 0.02, k + 0.95, str(k), C.ZWART, 2)
    for p, c in LADDER.items(): A.lijn(0, 0, ub, ub / math.log(p), c)           # straal door (k ln p, k)
    for e in range(0, 11):
        if ua <= e <= ub: A.lijn(e, ka - 0.05, e, kb + 1, C.RASTER)
    w = 0.9 * (ub - ua) / 900 if uit else 0.012
    for n in range(2, mN + 1):
        u = math.log(n); k = Om[n]
        if not (ua <= u <= ub and ka <= k <= kb): continue
        if Lam[n] > 0: A.vak(u - w / 2, k, w, 0.9 * Lam[n] / LN, GRIJS)
        elif n in C.SEMD: A.vak(u - w / 2, k, w, 0.12, C.kleur(C.SEMD[n][3]))
        else: A.vak(u - w / 2, k, w, 0.05, LGRIJS)
    if not uit:
        for n in range(2, 401):
            if Lam[n] > 0 or (n in C.SEMD and n <= 130): A.tekst(math.log(n) - 0.03, Om[n] + 0.9 * Lam[n] / LN + 0.2 if Lam[n] > 0 else Om[n] + 0.3, str(n), C.ZWART, 1)
    A.rand(); return A
box_uit = (0.5, LN + 0.05, 1, 13); box_in = (0.55, 6.0, 1, 8)
img = C.Img(900, 900); A = teken(img, box_uit, True); A.kader(*box_in); img.save(C.OUT + '3110_mangoldt_uit.png')
img = C.Img(900, 900); teken(img, box_in, False); img.save(C.OUT + '3110_mangoldt_in.png')
print('tijd', round(time.time() - t0, 1), 's')
