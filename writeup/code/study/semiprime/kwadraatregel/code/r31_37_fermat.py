"""37: Fermat-leugenaars: F(m) = #{1 ≤ a < m : a^{m−1} ≡ 1 (mod m)}; voor m = pq is F = ggd(p−1,m−1)·ggd(q−1,m−1) = ggd(p−1,q−1)²."""
import sys, os, math, time; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from collections import Counter
def F_formule(p, q):
    m = p * q; return math.gcd(p - 1, m - 1) * math.gcd(q - 1, m - 1)
def F_bruut(m): return sum(1 for a in range(1, m) if pow(a, m - 1, m) == 1)
t = time.time(); fout = []
for a, b, m, p, q in C.S:
    if m > 3000: break
    if F_bruut(m) != F_formule(p, q): fout.append(m)
print(f"brute kracht voor m ≤ 3000 ({sum(1 for r in C.S if r[2] <= 3000)} getallen) in {time.time()-t:.1f} s: afwijkingen {fout}")
print("ggd(p−1,m−1)·ggd(q−1,m−1) = ggd(p−1,q−1)² voor alle 3000:", all(F_formule(p, q) == math.gcd(p - 1, q - 1) ** 2 for a, b, m, p, q in C.S))
FL = {m: F_formule(p, q) for a, b, m, p, q in C.S}
def teken(v, r):
    v.lijn(v.x0, v.x0 - 1, v.x1, v.x1 - 1, C.RASTER)
    for g in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 30):
        if v.binnen(v.x0, g * g): v.lijn(v.x0, g * g, v.x1, g * g, C.RASTER)
    for p in C.PR: v.stip(p, p - 1, r, C.ZWART)                      # priemen: alle m−1 getuigen zijn 'leugenaars'
    for a, b, m, p, q in C.S: v.stip(m, FL[m], r, C.kleur(p))
C.tweeluik('3137_fermat', teken, (0, C.mN, 0, C.mN), (0, C.mN, 0, 420), H=700, r_uit=1.2, r_in=2.2)
V = Counter(FL.values()); tot = len(FL)
print("verdeling F(m):", sorted(V.items())[:10])
print(f"F = 4 (minimum: ±1 en twee andere) bij {V[4]} van {tot} = {V[4]/tot:.3f}; max F = {max(V)} bij m = {[m for m in FL if FL[m]==max(V)]}")
# aandeel leugenaars F/φ(m) = 1/(λ/g)·…: F/φ = g²/((p−1)(q−1)); grootste aandeel
best = max(C.S, key=lambda r: FL[r[2]] / ((r[3] - 1) * (r[4] - 1)))
print(f"grootste leugenaaraandeel F/φ: m = {best[2]} = {best[3]}·{best[4]}, F = {FL[best[2]]}, F/φ = {FL[best[2]]/((best[3]-1)*(best[4]-1)):.4f}; F/φ > 1/2 is onmogelijk zonder Carmichael (Korselt 1899), Baillie–Wagstaff 1980 / Pomerance tellen psp(2) tot x")
# basis 2 specifiek: hoeveel m uit de lijst zijn psp(2)?
psp2 = [m for a, b, m, p, q in C.S if pow(2, m - 1, m) == 1]
print(f"Fermat-pseudopriemen basis 2 (psp(2)) op de lijst: {len(psp2)} → {psp2}")
