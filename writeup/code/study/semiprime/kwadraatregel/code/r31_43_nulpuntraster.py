"""Ronde 31.43: 'nulpunt-raster' — priemen op (p mod γ₁, p mod γ₂) met γ₁ = 14,134725142, γ₂ = 21,022039639 (continue mod).
Verwachting: niets (de fasen e^{iγ ln p} van de expliciete formule zijn niet p mod γ). Eerlijke toets: χ² op een 7×7-raster
en Kolmogorov–Smirnov per as, met de oneven getallen als controle."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
G1, G2 = 14.134725142, 21.022039639
pts = [(p % G1, p % G2) for p in C.PR]
odd = [(n % G1, n % G2) for n in range(3, C.mN + 1, 2)]
def chi2(P, k=7):
    h = [[0] * k for _ in range(k)]
    for x, y in P: h[int(x / G1 * k)][int(y / G2 * k)] += 1
    e = len(P) / (k * k); return sum((h[i][j] - e) ** 2 / e for i in range(k) for j in range(k))
def ks(xs, L):
    xs = sorted(xs); n = len(xs); d = 0.0
    for i, x in enumerate(xs): d = max(d, abs((i + 1) / n - x / L), abs(i / n - x / L))
    return d
for naam, P in (('priemen', pts), ('oneven controle', odd)):
    n = len(P)
    print(naam, 'n =', n, ' chi2(48 vg) =', round(chi2(P), 1), ' KS γ1 =', round(ks([x for x, _ in P], G1), 4), ' KS γ2 =', round(ks([y for _, y in P], G2), 4),
          ' KS 5%-grens =', round(1.358 / math.sqrt(n), 4))
# zeta-fase die er wél toe doet: e^{iγ ln p}; som over priemen gedeeld door √N (Weyl-equidistributie van γ ln p / 2π)
for g in (G1, G2):
    s = sum(math.cos(g * math.log(p)) for p in C.PR); c = sum(math.sin(g * math.log(p)) for p in C.PR)
    print('|Σ e^{iγ ln p}|/√N voor γ =', g, ':', round(math.hypot(s, c) / math.sqrt(len(C.PR)), 2))
# het enige 'patroon': gehele getallen liggen op diagonalen x−y ≡ const (mod 1 stapjes): (n+1) schuift beide met 1
RO = (214, 39, 40); GR = (200, 200, 200)
def teken(v, r):
    if v.x1 - v.x0 < 10:                                          # ingezoomd: teken ook alle oneven getallen als grijze stipjes
        for x, y in odd: v.stip(x, y, max(r - 2.5, 1), GR)
    for x, y in pts: v.stip(x, y, r, RO)
    v.lijn(0, 0, G1, 0, C.ZWART); v.lijn(0, 0, 0, G2, C.ZWART); v.lijn(G1, 0, G1, G2, C.ZWART); v.lijn(0, G2, G1, G2, C.ZWART)
C.tweeluik('3143_nulpuntraster', teken, (-0.3, G1 + 0.3, -0.3, G2 + 0.3), (0, 4, 0, 4), W=900, H=900, r_uit=2.0, r_in=5.0)
print('klaar', round(time.time() - T0, 2), 's')
