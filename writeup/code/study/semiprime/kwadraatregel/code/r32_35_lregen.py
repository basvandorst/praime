"""32-35 L-regen: nulpunten van L(s,χ) voor de reële primitieve karakters mod 3,4,5,7,8,11,12.
Raster χ (rijen) × t (0<t≤30); elk nulpunt een stip, even karakters blauw, oneven karakters rood. Lage nulpunten
worden schaars (one-level density, Iwaniec–Luo–Sarnak 2000): vlak boven t=0 valt er vrijwel 'geen regen'.
Z_χ(t) = reële Hardy-functie via Hurwitz-zeta (Euler–Maclaurin); Hurwitz-waarden worden per modulus en per t
gedeeld over de karakters. Complexe karakters zijn weggelaten (geen enkele reële Hardy-functie); eerlijke terugval
op de reële karakters zoals het plan toestaat."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
import r32_lfunc as Lf
from r31_paneel import Paneel
t0 = time.time()
MOD = [3, 4, 5, 7, 8, 11, 12]
rows = []                                                          # (q, even, maker)
for q in MOD:
    for k in Lf.karakters(q):
        if k[1] and all(abs(v.imag) < 1e-9 for v in k[0]):
            Z, a, eps = Lf.Z_chi_maker(k[0], q)
            rows.append((q, k[2], Z))
TG0, TG1, ST = 0.15, 30.0, 0.05
tgrid = [TG0 + ST * i for i in range(int((TG1 - TG0) / ST) + 1)]
zeros = [[] for _ in rows]
for ti in range(len(tgrid) - 1):                                   # sign-change scan met gedeelde Hurwitz
    ta, tb = tgrid[ti], tgrid[ti + 1]
    hwa = {}; hwb = {}
    for (q, ev, Z) in rows:
        if q not in hwa:
            sa = 0.5 + 1j * ta; sb = 0.5 + 1j * tb
            hwa[q] = [0j] + [Lf.hurwitz(sa, b / q) for b in range(1, q + 1)]
            hwb[q] = [0j] + [Lf.hurwitz(sb, b / q) for b in range(1, q + 1)]
    for r, (q, ev, Z) in enumerate(rows):
        va = Z(ta, hwa[q])[0]; vb = Z(tb, hwb[q])[0]
        if va * vb < 0:
            lo, hi, fl = ta, tb, va
            for _ in range(28):
                m = (lo + hi) / 2; fm = Z(m)[0]
                if fl * fm <= 0: hi = m
                else: lo, fl = m, fm
            zeros[r].append((lo + hi) / 2)
# ---- controlemeting ----
tot = sum(len(z) for z in zeros)
print(f'{len(rows)} reële primitieve karakters, {tot} nulpunten met 0<t≤30')
for r, (q, ev, Z) in enumerate(rows):
    eerste = zeros[r][0] if zeros[r] else None
    print(f'  mod {q:2d} {"even " if ev else "oneven"}: {len(zeros[r])} nulpunten, eerste t = {eerste:.4f}' if eerste else f'  mod {q}: geen')
laagste = min((zeros[r][0], rows[r][0]) for r in range(len(rows)) if zeros[r])
print(f'laagste nulpunt over alle families: t = {laagste[0]:.4f} (mod {laagste[1]}); onder t≈6 vrijwel leeg → uitdunning')

# ---- beeld ----
BLU = (31, 119, 180); RED = (214, 39, 40)
def paneel(img, box, t1, r=4, labels=True):
    A = Paneel(img, *box, 0, t1, -0.6, len(rows) - 0.4)
    A.xas(5.0, label=True)
    for r0 in range(len(rows)):
        A.lijn(0, r0, t1, r0, (235, 235, 230))
    for r0, (q, ev, Z) in enumerate(rows):
        col = BLU if ev else RED
        for g in zeros[r0]:
            if g <= t1: A.stip(g, r0, r, col)
        if labels: A.tekst(0.2, r0 + 0.12, q, C.ZWART, 2)
    A.rand(); return A
img = C.Img(900, 900)
A = paneel(img, (60, 20, 880, 880), 30.0, r=4); A.kader(0, 10, -0.6, len(rows) - 0.4)
img.save(C.OUT + '3235_lregen_uit.png')
img = C.Img(900, 900)
B = paneel(img, (60, 20, 880, 880), 10.0, r=7)                     # zoom t<10: de uitdunning
img.save(C.OUT + '3235_lregen_in.png')
print('tijd', round(time.time() - t0, 1), 's')
