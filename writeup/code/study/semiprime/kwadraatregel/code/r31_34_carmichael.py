"""34: Carmichael λ(m) = lcm(p−1, q−1) tegen m; kleur g = ggd(p−1, q−1) (= ggd(p−1, 2b))."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from collections import Counter
# sequentiële kleur naar g (2 licht ... groot donker), één tint oranje/rood
GK = {2: (253, 190, 133), 4: (253, 141, 60), 6: (230, 85, 13), 8: (166, 54, 3), 10: (120, 40, 0), 12: (120, 40, 0)}
def gk(g): return GK.get(min(g, 12), (80, 20, 0))
def lam(p, q): return (p - 1) * (q - 1) // math.gcd(p - 1, q - 1)
def teken(v, r):
    v.lijn(v.x0, v.x0 - 1, v.x1, v.x1 - 1, C.RASTER)                  # λ(p) = p − 1
    for k in (2, 3, 4, 6): v.lijn(v.x0, v.x0 / k, v.x1, v.x1 / k, C.RASTER)   # λ ≈ m/k
    for p in C.PR: v.stip(p, p - 1, r, C.ZWART)
    for a, b, m, p, q in C.S: v.stip(m, lam(p, q), r, gk(math.gcd(p - 1, q - 1)))
C.tweeluik('3134_carmichael', teken, (0, C.mN, 0, C.mN), (0, C.mN, 0, 800), H=700, r_uit=1.2, r_in=2.0)
G = Counter(math.gcd(p - 1, q - 1) for a, b, m, p, q in C.S)
tot = len(C.S)
print("verdeling g = ggd(p−1,q−1):", sorted(G.items())[:12])
print(f"g = 2: {G[2]/tot:.4f}; g deelbaar door 3 (3 | p−1 en 3 | q−1): {sum(n for g, n in G.items() if g % 3 == 0)/tot:.4f}  (heuristiek 1/4 bij onafh. priemen)")
print("controle ggd(p−1,q−1) = ggd(p−1, 2b):", all(math.gcd(p - 1, q - 1) == math.gcd(p - 1, 2 * b) for a, b, m, p, q in C.S))
# λ(m)/φ(m) = 1/g; gemiddelde en aandeel λ = φ/2 (maximaal mogelijk)
import statistics as st
print(f"gem λ/φ = {st.mean(1/math.gcd(p-1,q-1) for a,b,m,p,q in C.S):.4f}; λ = φ/2 bij {G[2]} van {tot}")
# hoeveel m met λ(m) | m−1 (Korselt-criterium: Carmichael-getal)?
print("Korselt λ(m) | m−1 op lijst:", sum(1 for a, b, m, p, q in C.S if (m - 1) % lam(p, q) == 0), "(verwacht 0: Carmichael-getallen hebben ≥ 3 priemfactoren)")
# heuristiek voor g = 2 bij 'onafhankelijke' priemen: Π_{ℓ oneven priem} (1 − 1/(ℓ−1)²) (Artin-achtig product)
prod = 1.0
for l in C.PR[:2000]: prod *= 1 - 1 / (l - 1) ** 2
groot = [(a, b, m, p, q) for a, b, m, p, q in C.S if p >= 17]
print(f"Artin-achtig product Π(1−1/(ℓ−1)²) = {prod:.4f}; g = 2 bij p ≥ 17: {sum(1 for a,b,m,p,q in groot if math.gcd(p-1,q-1)==2)/len(groot):.4f} (n={len(groot)}); bij p = 3 altijd 2, bij p = 5, 7 precies de helft")
