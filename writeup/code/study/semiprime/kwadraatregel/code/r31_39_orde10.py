"""39: multiplicatieve orde van 10 mod m (periodelengte van 1/m) tegen m, priemen en lijst (m coprime met 10)."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from collections import Counter
def fact(n):
    f = []; m = n
    while m > 1:
        p = C.spf[m]; f.append(p)
        while m % p == 0: m //= p
    return f
def ordn(g, n, lam):
    k = lam
    for p in set(fact(lam)):
        while k % p == 0 and pow(g, k // p, n) == 1: k //= p
    return k
OP = {p: ordn(10, p, p - 1) for p in C.PR if p != 5}  # 5 | 10: geen zuivere periode
OL = {}
for a, b, m, p, q in C.S:
    if 5 in (p, q): continue
    lam = (p - 1) * (q - 1) // math.gcd(p - 1, q - 1); OL[m] = (ordn(10, m, lam), lam)
def teken(v, r):
    v.lijn(v.x0, v.x0 - 1, v.x1, v.x1 - 1, C.RASTER)
    for k in (2, 3, 4, 6): v.lijn(v.x0, v.x0 / k, v.x1, v.x1 / k, C.RASTER)
    for p, o in OP.items(): v.stip(p, o, r, C.ZWART)
    for a, b, m, p, q in C.S:
        if m in OL: v.stip(m, OL[m][0], r, C.kleur(p))
C.tweeluik('3139_orde10', teken, (0, C.mN, 0, C.mN), (0, 900, 0, 900), H=800, r_uit=1.2, r_in=3.0)
pr = [p for p in OP if p > 5]
vol = sum(1 for p in pr if OP[p] == p - 1) / len(pr)
print(f"priemen p > 5 met periode p−1 (volle-periode-priemen, Gauss 1801 art. 315; Artin 1927, Hooley 1967 onder GRH: 0,37396): {vol:.4f} (n={len(pr)}); eerste: {[p for p in pr if OP[p]==p-1][:8]}")
lv = sum(1 for m in OL if OL[m][0] == OL[m][1]) / len(OL)
print(f"lijst (5 ∤ m, n={len(OL)}) met periode = λ(m): {lv:.4f}; periode = kgv(ord_p, ord_q): {all(OL[m][0] == OP[p]*OP[q]//math.gcd(OP[p],OP[q]) for a,b,m,p,q in C.S if m in OL)}")
# langste periode relatief: periode/m; en lijstgetallen met korte periode (repunit-delers 111…1)
kort = sorted(OL, key=lambda m: OL[m][0])[:8]
print("kortste periodes op de lijst:", [(m, OL[m][0]) for m in kort], " (delers van repunits R_k = (10^k−1)/9: 11·101 = 1111, 3·37 = 111, 7·13 = 91 | 999999)")
I = Counter((p - 1) // OP[p] for p in pr)
print("index (p−1)/ord_p(10):", sorted(I.items())[:8])
