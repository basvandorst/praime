"""32-40 Verstopte composieten tussen de kwadraten.
Zeef-overlevers (geen priemfactor ≤ N^0,4027) in het tussen-kwadraten-raster: n = r² + x met r = ⌊√n⌋, x ∈ [0,2r].
Met k = 2r − x geldt n = (r+1)² − (k+1); zodra k+1 = s² (k = 0,3,8,15,24,35,…) is n = (r+1−s)(r+1+s) een
exact verschil van kwadraten en dus samengesteld. Op die k's staan dus GEEN priemen (telling 0) en hopen de
samengestelde overlevers zich op — als schuine lijnen x = 2r − (s²−1) in het raster. Het profiel over k is vlak
voor priemen (op de verboden k's na) en een zaagtand voor overlevers. Eigen exacte telling (repo); de breuk
samengestelde overlevers hangt van de zeefgrens af (hier ~20%, repo-opstelling 2,4%)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); N = 10 ** 6; B = int(N ** 0.4027)
z = C.zeef(N)
surv = bytearray([1]) * (N + 1); surv[0] = surv[1] = 0
for p in range(2, B + 1):
    if z[p]:
        for m in range(p, N + 1, p): surv[m] = 0
# verzamel (x, r, prime?) voor overlevers; profiel over k
pts_p = []; pts_c = []; hp = [0] * 70; hc = [0] * 70
tot = nprime = 0
for n in range(3, N + 1):
    if surv[n]:
        tot += 1; r = math.isqrt(n); x = n - r * r; k = 2 * r - x
        if z[n]:
            nprime += 1; pts_p.append((x, r))
            if k < 70: hp[k] += 1
        else:
            pts_c.append((x, r))
            if k < 70: hc[k] += 1
ncomp = tot - nprime
sqk = set(s * s - 1 for s in range(1, 10))
print(f'N={N}, zeefgrens B=N^0,4027={B}; overlevers {tot}, priem {nprime}, samengesteld {ncomp} ({100*ncomp/tot:.1f}%)')
verboden_priem = sum(hp[k] for k in sqk if k < 70)
print(f'priemtelling op verboden k (s²−1): {verboden_priem} (moet 0 zijn)')
print('composiet-spikes op k=0,3,8,15,24: ' + ', '.join(str(hc[k]) for k in (0, 3, 8, 15, 24)) +
      f'  tegen gemiddelde elders {sum(hc[k] for k in range(70) if k not in sqk)/ (70-len([1 for k in sqk if k<70])):.1f}')

# ---- beeld ----
GR = (175, 175, 175); RED = (214, 39, 40); RMAX = math.isqrt(N)
def grid(img, box, r0, r1, xr0, xr1, pt=0.6):
    A = Paneel(img, *box, xr0, xr1, r0, r1); A.xas((xr1 - xr0) // 5 // 100 * 100 or 200, label=True); A.yas((r1 - r0) // 5 // 50 * 50 or 100)
    for (x, r) in pts_p:
        if r0 <= r <= r1 and xr0 <= x <= xr1: A.stip(x, r, pt, GR)
    for (x, r) in pts_c:
        if r0 <= r <= r1 and xr0 <= x <= xr1: A.stip(x, r, pt + 0.4, RED)
    A.rand(); return A
def profiel(img, box):
    hmax = max(max(hp[:60]), max(hc[:60])) * 1.05
    A = Paneel(img, *box, -0.5, 59.5, 0, hmax); A.yas(hmax // 5 // 50 * 50 or 50); A.xas(5.0, label=True)
    for k in range(60):
        A.vak(k - 0.45, 0, 0.42, hp[k], GR); A.vak(k + 0.03, 0, 0.42, hc[k], RED)
    for k in sqk:
        if k < 60: A.lijn(k, 0, k, hmax, (120, 120, 200))
    A.rand(); return A

img = C.Img(900, 900)
A = grid(img, (60, 20, 880, 470), 100, RMAX, 0, 2 * RMAX, pt=0.4); A.kader(0, 300, 100, 260)
B2 = profiel(img, (60, 510, 880, 880))
img.save(C.OUT + '3240_verstopt_uit.png')

img = C.Img(900, 900)
grid(img, (60, 20, 880, 880), 100, 260, 0, 320, pt=1.4)            # zoom: schuine lijnen scherp
img.save(C.OUT + '3240_verstopt_in.png')
print('tijd', round(time.time() - t0, 1), 's')
