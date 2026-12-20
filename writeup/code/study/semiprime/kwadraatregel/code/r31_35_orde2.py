"""35: orde van 2 mod m: raster (m, ord_m(2)/λ(m)); priemen vs lijst; Mersenne-structuur en Artin-constante."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from collections import Counter
def ord2(n, lam):
    # kleinste deler k van lam met 2^k ≡ 1 (mod n)
    k = lam
    for p in set(fact(lam)):
        while k % p == 0 and pow(2, k // p, n) == 1: k //= p
    return k
def fact(n):
    f = []; m = n
    while m > 1:
        p = C.spf[m]; f.append(p)
        while m % p == 0: m //= p
    return f
OP = {p: ord2(p, p - 1) for p in C.PR}
OL = {}
for a, b, m, p, q in C.S:
    lam = (p - 1) * (q - 1) // math.gcd(p - 1, q - 1); OL[m] = (ord2(m, lam), lam)
def teken(v, r):
    k = 1
    while k < 2000 and (1 / k - 1 / (k + 1)) * v.sy >= 2.5:          # hulplijnen 1/k zolang ze te onderscheiden zijn
        if v.binnen(v.x0, 1 / k): v.lijn(v.x0, 1 / k, v.x1, 1 / k, C.RASTER)
        k += 1
    for p in C.PR: v.stip(p, OP[p] / (p - 1), r, C.ZWART)
    for a, b, m, p, q in C.S: v.stip(m, OL[m][0] / OL[m][1], r, C.kleur(p))
C.tweeluik('3135_orde2', teken, (0, C.mN, 0, 1.02), (0, C.mN, 0, 0.06), H=700, r_uit=1.3, r_in=2.0)
# meting: Artin: aandeel priemen met 2 primitieve wortel → 0,3739558 (Hooley 1967 onder GRH)
art = sum(1 for p in C.PR if OP[p] == p - 1) / len(C.PR)
vol = sum(1 for m in OL if OL[m][0] == OL[m][1]) / len(OL)
print(f"priemen met ord_p(2) = p−1: {art:.4f} (Artin-constante 0,37396); lijst met ord_m(2) = λ(m): {vol:.4f}")
# ord_m(2) = kgv(ord_p 2, ord_q 2); controleer; en Mersenne: m | 2^k−1 ⇔ ord_m(2) | k
print("ord_m(2) = kgv(ord_p, ord_q):", all(OL[m][0] == OP[p] * OP[q] // math.gcd(OP[p], OP[q]) for a, b, m, p, q in C.S))
mers = [(k, 2 ** k - 1) for k in range(2, 20)]
for k, M in mers:
    dl = [m for m in OL if M % m == 0]; dp = [p for p in C.PR if M % p == 0]
    if dl or (k in (11, 23)): print(f"  2^{k}−1 = {M}: lijstdelers {dl[:6]}{'…' if len(dl)>6 else ''}, priemdelers {dp}")
# verdeling index (p−1)/ord
I = Counter((p - 1) // OP[p] for p in C.PR)
print("index (p−1)/ord_p(2):", sorted(I.items())[:8], " (verwacht ~ Artin-gewichten 0,374; 0,281; 0,083; …)")
