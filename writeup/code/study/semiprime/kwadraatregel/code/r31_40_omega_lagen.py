"""40: ω/Ω-laagjes: alle n ≤ m_N op (n mod 210, n div 210), kleur Ω(n) ∈ {1,2,3,4+}; de lijst = laag Ω=2 ∩ oneven ∩ kwadraatvrij."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from collections import Counter
OM = [0] * (C.mN + 1)
for n in range(2, C.mN + 1): OM[n] = C.Omega(n)
# kleuren: Ω=1 zwart, lijst (Ω=2, oneven, kwadraatvrij) in p-kleur, overige Ω=2 (even 2q, p²) lichtblauw, Ω=3 grijs, Ω≥4 heel licht
K2 = (166, 206, 227); K3 = (205, 205, 200); K4 = (236, 236, 232)
def kl(n):
    if n in C.PRS or n == 2: return C.ZWART
    o = OM[n]
    if o == 2: return C.kleur(C.spf[n]) if n in C.SEMD else K2
    return K3 if o == 3 else K4
def teken(v, r):
    for n in range(2, C.mN + 1):
        x, y = n % 210, n // 210
        v.vak(x + 0.08, y + 0.08, 0.84, 0.84, kl(n))
C.tweeluik('3140_omega_lagen', teken, (0, 210, 0, 75), (0, 42, 0, 15), H=330, r_uit=1, r_in=1)
# meting
V = Counter(OM[n] for n in range(2, C.mN + 1)); x = C.mN
print("lagen Ω = 1,2,3,4+:", V[1], V[2], V[3], sum(c for o, c in V.items() if o >= 4))
print(f"Ω = 2 laag = {V[2]} = 3000 lijst + {sum(1 for n in range(4, x+1, 2) if OM[n]==2)} even 2q/4 + {sum(1 for n in range(9, x+1, 2) if OM[n]==2 and n not in C.SEMD)} oneven kwadraten p²")
L = x * math.log(math.log(x)) / math.log(x)
print(f"Landau 1909: #{{n ≤ x: Ω(n)=2}} ~ x ln ln x / ln x = {L:.0f} (gemeten {V[2]}; verhouding {V[2]/L:.3f}; bekende trage convergentie)")
# kolommen: welke restklassen mod 210 dragen priemen / lijst?
kolP = Counter(p % 210 for p in C.PR); kolL = Counter(m % 210 for a, b, m, p, q in C.S)
cop = [c for c in range(210) if math.gcd(c, 210) == 1]
print(f"kolommen met priemen: {len(kolP)} ({len(cop)} coprieme + {sorted(set(kolP)-set(cop))}); kolommen met lijstgetallen: {len(kolL)} van 210 (oneven: 105); lijst in coprieme kolommen: {sum(kolL[c] for c in cop)} = p ≥ 11")
print("gem Ω over n ≤ m_N:", round(sum(OM[2:]) / (x - 1), 3), "; Hardy–Ramanujan 1917: ~ ln ln x + 1,0346 =", round(math.log(math.log(x)) + 1.0346, 3))
