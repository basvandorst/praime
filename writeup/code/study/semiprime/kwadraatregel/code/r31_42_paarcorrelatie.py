"""Ronde 31.42: paarcorrelatie R2(x) van ontvouwde priemen (gat/ln p) en lijstgetallen (gat/lokale gemiddelde afstand),
tegen GUE 1 − (sin πx/πx)² (Montgomery 1973 / Odlyzko 1987) en tegen Poisson R2 ≡ 1."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
def ontvouw_priem(P):
    x = [0.0]
    for i in range(1, len(P)): x.append(x[-1] + (P[i] - P[i - 1]) / math.log(P[i - 1]))
    return x
def ontvouw_lokaal(M, half=50):
    g = [M[i + 1] - M[i] for i in range(len(M) - 1)]; x = [0.0]
    for i in range(len(g)):
        lo, hi = max(0, i - half), min(len(g), i + half + 1)
        x.append(x[-1] + g[i] / (sum(g[lo:hi]) / (hi - lo)))
    return x
def R2(x, xmax=4.0, dx=0.1):
    """Histogram van alle paarafstanden ≤ xmax, genormeerd per eenheid: Poisson geeft 1."""
    nb = int(round(xmax / dx)); h = [0] * nb; n = len(x)
    for i in range(n):
        j = i + 1
        while j < n and x[j] - x[i] < xmax:
            h[int((x[j] - x[i]) / dx)] += 1; j += 1
    return [c / (n * dx) for c in h]
def gue(t): return 1 - (math.sin(math.pi * t) / (math.pi * t)) ** 2 if t else 0.0
import random
random.seed(31)
def dither(M): return [m + random.uniform(-1, 1) for m in M]       # gehele posities → continuüm (orde blijft, gat ≥ 2)
M_s = [r[2] for r in C.S]
xs_p = ontvouw_priem(C.PR); xs_s = ontvouw_lokaal(M_s)              # ruw (kam)
xd_p = ontvouw_priem(dither(C.PR)); xd_s = ontvouw_lokaal(dither(M_s))   # gedithered
print('controle gemiddelde ontvouwde gat: priemen', round(xs_p[-1] / (len(xs_p) - 1), 3), ' lijst', round(xs_s[-1] / (len(xs_s) - 1), 3))
DX = 0.1; XM = 4.0
Rp, Rs = R2(xd_p, XM, DX), R2(xd_s, XM, DX); NB = len(Rp)
mid = [(i + .5) * DX for i in range(NB)]
DXf = 0.05; Rpf, Rsf = R2(xs_p, 1.2, DXf), R2(xs_s, 1.2, DXf); NBf = len(Rpf); midf = [(i + .5) * DXf for i in range(NBf)]
print('ruwe kam lijst (dx=0,05, x<1,2):', [round(v, 1) for v in Rsf])
def afst(R, mod): return math.sqrt(sum((R[i] - mod(mid[i])) ** 2 for i in range(NB)) / NB)
poi = lambda t: 1.0
print('(gedithered) RMS-afstand tot GUE / Poisson: priemen', round(afst(Rp, gue), 3), round(afst(Rp, poi), 3), '; lijst', round(afst(Rs, gue), 3), round(afst(Rs, poi), 3))
# variantie van ontvouwde gaten (Poisson 1, GUE ≈ 0,18)
def var(x):
    g = [x[i + 1] - x[i] for i in range(len(x) - 1)]; m = sum(g) / len(g); return sum((t - m) ** 2 for t in g) / len(g)
print('variantie ontvouwd gat: priemen', round(var(xs_p), 3), ' lijst', round(var(xs_s), 3))
# minimale genormeerde afstand: priemen hebben gat ≥ 2 → gat/ln p ≥ 2/ln p (pariteitsgat)
print('R2 priemen eerste bins', [round(v, 2) for v in Rp[:6]], ' lijst', [round(v, 2) for v in Rs[:6]])
BL = (31, 119, 180); RO = (214, 39, 40); GR = (90, 90, 90)
def teken(v, r):
    for yy in (0, .5, 1, 1.5, 2, 2.5, 3): v.lijn(v.x0, yy, v.x1, yy, C.RASTER)
    for xx in range(0, 5): v.lijn(xx, v.y0, xx, v.y1, C.RASTER)
    v.lijn(v.x0, 1, v.x1, 1, (150, 150, 150))                                        # Poisson
    n = 400                                                                           # GUE-kromme
    for i in range(n):
        t0 = v.x0 + (v.x1 - v.x0) * i / n; t1 = v.x0 + (v.x1 - v.x0) * (i + 1) / n
        v.lijn(max(t0, 1e-9), gue(max(t0, 1e-9)), t1, gue(t1), GR)
    fijn = v.x1 <= 1.5
    paren = ((Rpf, midf, RO, -0.006), (Rsf, midf, BL, 0.006)) if fijn else ((Rp, mid, RO, -0.012), (Rs, mid, BL, 0.012))
    for R, md, c, dxo in paren:                                                       # staafjes/stippen per bin
        for i in range(len(R)):
            if v.x0 <= md[i] <= v.x1:
                xx = md[i] + dxo * (v.x1 - v.x0) / 4
                v.lijn(xx, 0, xx, min(R[i], v.y1), c); v.stip(xx, min(R[i], v.y1), r, c)
    v.tekst(v.x0 + .02 * (v.x1 - v.x0), v.y1 - .02 * (v.y1 - v.y0), 1, GR, 2)
C.tweeluik('3142_paarcorrelatie', teken, (0, 4, -0.05, 1.75), (0, 1.2, -0.05, 3.2), W=900, H=600, r_uit=2, r_in=5)
print('klaar', round(time.time() - T0, 2), 's')
