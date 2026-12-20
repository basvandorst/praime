"""Ronde 31.45: Kloosterman-achtig raster (p mod 31, q mod 31) van de lijst; kleur = fase e^{2πi(p+q)/31} (louter hoek),
helderheid = aantal. Voor vaste m-klasse c liggen de cellen op de modulaire hyperbool xy ≡ c (mod 31); de som van de fase
daarover is de Kloosterman-som K(1,c;31), Weil-grens |K| ≤ 2√31 ≈ 11,1 (Kloosterman 1926, Weil 1948)."""
import sys, math, cmath, time, colorsys
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
Q = 31
tel = [[0] * Q for _ in range(Q)]
for a, b, m, p, q in C.S: tel[p % Q][q % Q] += 1
Ntot = len(C.S)
def e(x): return cmath.exp(2j * math.pi * x / Q)
# meting 1: Weyl-som van de fase over de lijst
W = sum(tel[x][y] * e(x + y) for x in range(Q) for y in range(Q))
print('|Σ e((p+q)/31)| over lijst =', round(abs(W), 2), ' /√N =', round(abs(W) / math.sqrt(Ntot), 3), ' /N =', round(abs(W) / Ntot, 4))
# meting 2: echte Kloosterman-sommen K(1,c;31) = Σ_{xy≡c} e(x+y) en de gewogen variant over de lijst per m-klasse
inv = {x: pow(x, Q - 2, Q) for x in range(1, Q)}
Kl = {c: sum(e(x + c * inv[x]) for x in range(1, Q)) for c in range(1, Q)}
print('max |K(1,c;31)| =', round(max(abs(v) for v in Kl.values()), 3), ' Weil-grens 2√31 =', round(2 * math.sqrt(Q), 3),
      ' gemiddeld |K|² =', round(sum(abs(v) ** 2 for v in Kl.values()) / (Q - 1), 2), '(≈ Q−1 =', Q - 1, ' voor Weil-schaal)')
# cellen met p ≡ 0 of q ≡ 0 (p = 31 of q = 31)
r0 = sum(tel[0][y] for y in range(Q)) + sum(tel[x][0] for x in range(Q))
print('lijstgetallen met 31 | m:', r0, ' verwacht bij toeval 2N/31 =', round(2 * Ntot / Q, 1))
# gelijkverdeling over de 900 cellen met x,y ≠ 0: chi²
e_cel = (Ntot - r0) / ((Q - 1) ** 2)
chi = sum((tel[x][y] - e_cel) ** 2 / e_cel for x in range(1, Q) for y in range(1, Q))
print('chi² over 900 cellen (899 vg) =', round(chi, 1), ' (verwacht ≈ 899 ± 42)')
mx = max(max(r) for r in tel)
def hsv(h, s, v):
    r, g, b = colorsys.hsv_to_rgb(h % 1.0, s, v); return (int(r * 255), int(g * 255), int(b * 255))
HYP = {(x, (inv[x]) % Q) for x in range(1, Q)}         # hyperbool xy ≡ 1
def teken(v, r):
    fijn = v.x1 - v.x0 <= 12
    for x in range(Q):
        for y in range(Q):
            n = tel[x][y]
            if n == 0: c = (245, 245, 243)
            else: c = hsv((x + y) / Q, 0.85, 0.45 + 0.55 * min(1, n / 8))
            v.vak(x, y, 1, 1, c)
    if fijn:
        for x in range(Q):
            for y in range(Q):
                if v.binnen(x + .5, y + .5):
                    n = tel[x][y]
                    v.tekst(x + 0.15, y + 0.85, n, C.WIT if n else (170, 170, 170), 3)
                    if (x, y) in HYP:                     # xy ≡ 1 omranden
                        for (xa, ya, xb, yb) in ((x, y, x + 1, y), (x + 1, y, x + 1, y + 1), (x + 1, y + 1, x, y + 1), (x, y + 1, x, y)):
                            v.lijn(xa + .02 * (1 if xa == x else -1), ya + .02 * (1 if ya == y else -1), xb + .02 * (1 if xb == x else -1), yb + .02 * (1 if yb == y else -1), C.ZWART)
    for k in range(Q + 1):
        v.lijn(k, 0, k, Q, C.WIT); v.lijn(0, k, Q, k, C.WIT)
C.tweeluik('3145_kloosterman', teken, (0, Q, 0, Q), (3, 13, 3, 13), W=900, H=900)
print('klaar', round(time.time() - T0, 2), 's')
