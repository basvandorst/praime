"""32-38 Montgomery–Soundararajan-lijn: de genormeerde variantie van ψ in korte intervallen.
V(H) = Var(ψ(x+H)−ψ(x)) / (H·ln x) daalt lineair in ln H: V(H) = 1 − (ln H − 1 + γ + ln2π)/λ, λ = ln x
(Montgomery–Soundararajan 2004). Gemeten uit de priemmachten in [2·10⁶, 2·10⁷] (λ ≈ 15,7); de kleine
afwijkingen per H (±enkele %) zijn de slinger van de zeta-nulpunten. De lichte referentielijnen tonen de wet
voor grotere λ (17,8 / 23 / 27,6 / 34,5): bredere decaden, zelfde helling −1/λ."""
import sys, math, time, bisect
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); G = 0.5772156649; L2P = math.log(2 * math.pi)
Xlo, Xhi = 2 * 10 ** 6, 2 * 10 ** 7
z = C.zeef(Xhi)
ev = []
for p in range(2, Xhi):
    if z[p]:
        lp = math.log(p); q = p
        while q < Xhi:
            if q >= Xlo: ev.append((q, lp))
            q *= p
ev.sort(); pos = [e[0] for e in ev]
pref = [0.0]
for (_, w) in ev: pref.append(pref[-1] + w)
def psi_sum(a, b):
    return pref[bisect.bisect_left(pos, b)] - pref[bisect.bisect_left(pos, a)]
x = math.sqrt(Xlo * Xhi); lam = math.log(x)
def MSlijn(H, L): return 1 - (math.log(H) - 1 + G + L2P) / L
Hs = [int(round(10 ** (1 + 4.2 * i / 40))) for i in range(41)]
Hs = sorted(set(H for H in Hs if 10 <= H <= 150000))
meet = []
for H in Hs:
    nw = (Xhi - Xlo) // H
    vals = [psi_sum(Xlo + w * H, Xlo + (w + 1) * H) for w in range(nw)]
    m = sum(vals) / nw; var = sum((v - m) ** 2 for v in vals) / nw
    meet.append((math.log10(H), var / (H * lam), MSlijn(H, lam)))
rms = math.sqrt(sum((v - f) ** 2 for (_, v, f) in meet) / len(meet))
print(f'λ = ln x = {lam:.2f}; {len(meet)} H-waarden 10…1,5·10⁵')
for (lh, v, f) in meet[::6]:
    print(f'  H=10^{lh:.2f}: V gemeten {v:.3f}  MS-lijn {f:.3f}  Δ {100*(v-f):+.1f}%')
print(f'rms(V − MS-lijn) = {rms:.4f} (afwijkingen = slinger van de nulpunten)')

# ---- beeld ----
RED = (200, 40, 40); BLU = (31, 119, 180)
def paneel(img, box, show_fan=True):
    A = Paneel(img, *box, 0.8, 5.3, 0, 1.0); A.yas(0.2); A.xas(1.0, label=True)
    if show_fan:
        for L, c in [(17.8, (210, 210, 210)), (23.0, (205, 215, 225)), (27.6, (205, 225, 210)), (34.5, (225, 215, 205))]:
            xs = [1.0 + 4.0 * i / 200 for i in range(201)]
            A.kromme(xs, [MSlijn(10 ** u, L) for u in xs], c, 1)
    xs = [1.0 + 4.0 * i / 200 for i in range(201)]
    A.kromme(xs, [MSlijn(10 ** u, lam) for u in xs], BLU, 2)       # onze λ
    for (lh, v, f) in meet: A.stip(lh, v, 3, RED)
    A.rand(); return A
img = C.Img(900, 900)
A = paneel(img, (60, 20, 880, 880)); A.kader(1.0, 5.2, 0.15, 0.85)
img.save(C.OUT + '3238_msvarmean_uit.png')
# in: residuen (gemeten − MS-lijn) ×100 → de slinger
img = C.Img(900, 900)
B = Paneel(img, 60, 20, 880, 880, 0.8, 5.3, -8, 10); B.yas(2.0); B.xas(1.0, label=True)
B.lijn(0.8, 0, 5.3, 0, (180, 180, 180))
B.kromme([lh for (lh, v, f) in meet], [100 * (v - f) for (lh, v, f) in meet], BLU, 2)
for (lh, v, f) in meet: B.stip(lh, 100 * (v - f), 4, RED)
B.rand()
img.save(C.OUT + '3238_msvarmean_in.png')
print('tijd', round(time.time() - t0, 1), 's')
