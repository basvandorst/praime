"""32-37 Klassen stoten elkaar af: de covariantiematrix van restklasse-tellingen.
Tel ψ_a = Σ_{p^k≡a (q), in venster H} ln p over vensters en meet Cov(a,b). De voorspelling (eigen afleiding
in de repo, Montgomery–Soundararajan-stijl): Cov(a,a) = (H/φ)(ln(x/H)+1−γ−ln2π), Cov(a,b) = (H/φ²)·T(b·a⁻¹)
met T(r) = Σ_{χ≠χ₀} χ(r) ln q_χ (q_χ = conductor). Genormeerd T̂ = (φ²/H)·Cov: diagonaal warm, off-diagonaal
koud, en precies T(11) = 0 mod 12 als neutraal (wit) vakje. Gemeten (H=256/1024/4096) valt op de voorspelde T(r)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
import r32_lfunc as Lf
from r31_paneel import Paneel
t0 = time.time(); G = Lf.GAMMA; Xlo, Xhi = 10 ** 6, 10 ** 7
z = C.zeef(Xhi)
ev = []                                                            # (positie, ln p, p) voor priemmachten in [Xlo,Xhi)
for p in range(2, Xhi):
    if z[p]:
        lp = math.log(p); qq = p
        while qq < Xhi:
            if qq >= Xlo: ev.append((qq, lp, p))
            qq *= p
def conductor(chi, q):
    for d in range(1, q + 1):
        if q % d == 0 and all(abs(chi[a % q] - 1) < 1e-9 for a in range(1, q + 1) if math.gcd(a, q) == 1 and a % d == 1 % d):
            return d
    return q
def Tr(q):
    cls = [a for a in range(1, q) if math.gcd(a, q) == 1]
    nonp = [(k[0], conductor(k[0], q)) for k in Lf.karakters(q) if not all(abs(k[0][a % q] - 1) < 1e-9 for a in cls)]
    return {r: sum((chi[r % q] * math.log(cond)).real for (chi, cond) in nonp) for r in cls}, cls
def meet(q, H):
    cls = [a for a in range(1, q) if math.gcd(a, q) == 1]; idx = {a: i for i, a in enumerate(cls)}; nc = len(cls); phi = nc
    nw = (Xhi - Xlo) // H; s = [[0.0] * nc for _ in range(nw)]
    for (n, lp, p) in ev:
        w = (n - Xlo) // H
        if w < nw and math.gcd(p, q) == 1: s[w][idx[p % q]] += lp
    mean = [sum(s[w][i] for w in range(nw)) / nw for i in range(nc)]
    cov = [[sum((s[w][i] - mean[i]) * (s[w][j] - mean[j]) for w in range(nw)) / nw for j in range(nc)] for i in range(nc)]
    That = [[phi * phi / H * cov[i][j] for j in range(nc)] for i in range(nc)]
    return That, cls

# ---- controlemeting ----
print('conductor-wet T(r):')
for q in (12, 8):
    T, cls = Tr(q); print(f'  mod {q}: ' + ', '.join(f'T({r})={T[r]:+.2f}' for r in cls if r != 1))
for q in (12, 8):
    T, cls = Tr(q); idx = {a: i for i, a in enumerate(cls)}
    for H in (256, 1024, 4096):
        That, _ = meet(q, H)
        meas = {r: sum(That[idx[a]][idx[(a * r) % q]] for a in cls) / len(cls) for r in cls}
        print(f'  mod {q} H={H:4d}: ' + ', '.join(f'T̂({r})={meas[r]:+.2f}(≈{T[r]:+.2f})' for r in cls if r != 1))

# ---- beeld: genormeerde covariantiematrix T̂ bij H=1024 ----
Hdraw = 1024
def kl(v):                                                         # diverging: blauw(<0) – wit(0) – rood(>0), diagonaal verzadigt
    if v >= 0:
        t = min(1.0, v / 8.0); return (int(255 - t * 10), int(255 - t * 215), int(255 - t * 215))
    t = min(1.0, -v / 3.0); return (int(255 - t * 215), int(255 - t * 120), int(255 - t * 5))
def matpaneel(img, box, q, highlight=None):
    That, cls = meet(q, Hdraw); nc = len(cls)
    A = Paneel(img, *box, -0.5, nc - 0.5, -0.5, nc - 0.5)
    for i in range(nc):
        for j in range(nc):
            A.vak(j - 0.5, (nc - 1 - i) - 0.5, 1, 1, kl(That[i][j]))
            A.tekst(j - 0.35, (nc - 1 - i) - 0.08, f'{That[i][j]:.1f}'.replace('-', '-'), C.ZWART, 2)
    for i in range(nc):
        A.tekst(i, nc - 0.45, cls[i], (90, 90, 90), 2); A.tekst(-0.47, nc - 1 - i, cls[i], (90, 90, 90), 2)
    if highlight:                                                  # omkader de T(11)=0-cel
        a, b = highlight; i = cls.index(a); j = cls.index((a * b) % q)
        A.kader(j - 0.5, j + 0.5, (nc - 1 - i) - 0.5, (nc - 1 - i) + 0.5)
    A.rand(); return A

img = C.Img(900, 900)
matpaneel(img, (70, 60, 460, 450), 12, highlight=(5, 11))          # mod 12, markeer de neutrale cel
matpaneel(img, (490, 60, 880, 450), 8)                             # mod 8
# onder: gemeten T̂(r) over 3 H's vs voorspelde T(r)
BY = (520, 880)
A = Paneel(img, 70, BY[0], 880, BY[1], 0, 7, -3.5, 0.8)
A.yas(1.0); A.lijn(0, 0, 7, 0, (200, 200, 200))
labels = []
col = {12: (31, 119, 180), 8: (214, 39, 40)}
xpos = 0
for q in (12, 8):
    T, cls = Tr(q); idx = {a: i for i, a in enumerate(cls)}
    for r in [c for c in cls if c != 1]:
        A.lijn(xpos - 0.3, T[r], xpos + 0.3, T[r], (120, 120, 120))
        for H in (256, 1024, 4096):
            That, _ = meet(q, H); m = sum(That[idx[a]][idx[(a * r) % q]] for a in cls) / len(cls)
            A.stip(xpos, m, 4, col[q])
        A.tekst(xpos - 0.15, -3.3, r, C.ZWART, 2); xpos += 1
A.rand()
img.save(C.OUT + '3237_covariantie_uit.png')

# in: alleen mod 12, groot, met de neutrale cel scherp omkaderd
img = C.Img(900, 900)
matpaneel(img, (120, 120, 780, 780), 12, highlight=(5, 11))
img.save(C.OUT + '3237_covariantie_in.png')
print('tijd', round(time.time() - t0, 1), 's')
