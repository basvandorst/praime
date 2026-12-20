"""Vorm 14: kwadratische-reciprociteit-dambord (Gauss 1801, Disquisitiones art. 131–151; vermoed door Euler 1783 en Legendre 1785).
Raster (i,j) van oneven priemen p_i, p_j: kleur (p/q)(q/p) = ±1; dat is (−1)^{(p−1)(q−1)/4}: een dambord op p,q mod 4.
Ingezoomd: in elke cel ook het losse symbool (p/q) (boven de diagonaal) en (q/p) (eronder)."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
K = 160; P = C.PR[:K]                                    # eerste 160 oneven priemen (3 … 967)
idx = {p: i for i, p in enumerate(P)}
L = C.legendre
# meting 1: Gauss' wet voor alle 3000 lijstparen
ok = sum(1 for (_, _, _, p, q) in C.S if L(p, q) * L(q, p) == (-1) ** (((p - 1) // 2) * ((q - 1) // 2)))
neg = sum(1 for (_, _, _, p, q) in C.S if L(p, q) * L(q, p) == -1)
plus_pq = sum(1 for (_, _, _, p, q) in C.S if L(p, q) == 1)
print(f"Gauss' reciprociteitswet klopt voor {ok}/{len(C.S)} lijstparen; (p/q)(q/p) = −1 bij {neg} ({neg/len(C.S):.3f}) = precies de paren p≡q≡3 mod 4")
print(f"los symbool (p/q)=+1 bij {plus_pq}/{len(C.S)} = {plus_pq/len(C.S):.3f} (geen zichtbaar patroon, ≈ ½)")
in_raster = [(idx[p], idx[q]) for (_, _, _, p, q) in C.S if q in idx]
print(f"lijstparen binnen het raster van {K} priemen: {len(in_raster)}")
DONKER = (90, 70, 140); LICHT2 = (225, 222, 240); PLUS = (40, 140, 60); MIN = (200, 50, 40)
def teken(v, r):
    fijn = (v.x1 - v.x0) <= 40
    i0, i1 = max(0, int(v.x0) - 1), min(K, int(v.x1) + 2)
    for i in range(i0, i1):
        for j in range(i0, i1):
            if i == j: v.vak(i, j, 1, 1, C.LICHT); continue
            p, q = P[i], P[j]
            s = L(p, q) * L(q, p)
            v.vak(i, j, 1, 1, DONKER if s == -1 else LICHT2)
            if fijn:                                   # los symbool: (p_i / p_j) als klein vierkant
                sym = L(p, q)
                v.vak(i + 0.12, j + 0.12, 0.42, 0.42, PLUS if sym == 1 else MIN)
    for (i, j) in in_raster: v.stip(i + (0.74 if fijn else 0.5), j + (0.74 if fijn else 0.5), r, (255, 200, 0))
    if fijn:
        for i in range(i0, i1):
            v.tekst(i + 0.1, v.y0 + 0.9, P[i], C.ZWART, 2); v.tekst(v.x0 + 0.1, i + 0.9, P[i], C.ZWART, 2)
C.tweeluik('3114_reciprociteit', teken, (0, K, 0, K), (0, 24, 0, 24), r_uit=1.5, r_in=4.5)
print(f"tijd {time.time()-t0:.1f}s")
