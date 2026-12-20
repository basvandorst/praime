"""31-22 Kettingbreuk van q/p: raster (m, lengte) met binnen elke band de hoogte = ln(grootste wijzergetal)/ln m."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C

def kb(a, b):
    w = []
    while b: w.append(a // b); a, b = b, a % b
    return w
rows = []
for (a, b, m, p, q) in C.S:
    w = kb(q, p); rows.append((m, len(w), max(w), p, q))
def teken(v, r):
    for k in range(1, 14): v.lijn(0, k, 16000, k, C.RASTER)
    for m, k, g, p, q in rows:
        v.stip(m, k + 0.08 + 0.84 * math.log(g) / math.log(m), r, C.kleur(p))
C.tweeluik('3122_kettingbreuk', teken, (0, 16000, 0.5, 13), (0, 1600, 1.5, 7), r_uit=1.3, r_in=4.0)

# meting: Heilbronn (1969): gemiddelde lengte van a/p over a is (12 ln2/π²) ln p + 1.47
L = [k for _, k, _, _, _ in rows]
gem = sum(L) / len(L)
heil = sum((12 * math.log(2) / math.pi ** 2) * math.log(p) + 1.47 for (_, _, m, p, q) in C.S) / len(C.S)
tw = [(k, g) for (m, k, g, p, q) in rows if q == p + 2]
print(f'gemiddelde lengte kettingbreuk q/p: {gem:.3f}; Heilbronn-verwachting {heil:.3f}; max lengte {max(L)}')
print(f'tweelingen: {len(tw)}, alle lengte 3: {all(k == 3 for k, _ in tw)}, grootste wijzergetal = (p-1)/2: {all(g == (p-1)//2 for (m,k,g,p,q) in rows if q==p+2)}')
from collections import Counter; print('lengteverdeling', sorted(Counter(L).items()))
print(f'lengte 2 (q/p = a + 1/p, dus q ≡ 1 mod p): {sum(1 for k in L if k == 2)}')
