"""38: deelsom-raster: (n, s(n)) met s(n) = σ(n) − n − 1 (som van de echte delers zonder 1). Priemen 0; lijst s = p + q = 2a,
dus f = (σ(m) − m − 1)/2 en per p de rechte s = p + n/p."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
def sigma(n):
    s = 1; m = n
    while m > 1:
        p = C.spf[m]; e = 0
        while m % p == 0: m //= p; e += 1
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s
SG = {n: sigma(n) - n - 1 for n in range(3, C.mN + 1, 2)}
def teken(v, r):
    for p in (3, 5, 7, 11, 13): v.lijn(v.x0, p + v.x0 / p, v.x1, p + v.x1 / p, C.RASTER)   # rechten s = p + n/p
    for n in range(9, C.mN, 4): v.stip(n, 2 * n ** 0.5, 0.5, (170, 170, 170))                 # AM-GM: s ≥ 2√n op de lijst
    for n in range(9, C.mN + 1, 2):
        if n in C.PRS or n in C.SEMD: continue
        v.stip(n, SG[n], 0.5, (200, 200, 195))
    for p in C.PR: v.stip(p, 0, r, C.ZWART)
    for a, b, m, p, q in C.S: v.stip(m, SG[m], r, C.kleur(p))
C.tweeluik('3138_deelsom', teken, (0, C.mN, 0, 6000), (0, 1500, 0, 600), H=700, r_uit=1.2, r_in=2.5)
print("s(m) = p + q = 2a voor alle 3000:", all(SG[m] == 2 * a for a, b, m, p, q in C.S))
# wie ligt er nog onder de AM-GM-kromme 2√n behalve priemen (0)? verwacht: alleen kwadraten p² (s = p = √n)
onder = [n for n in SG if 0 < SG[n] < 2 * n ** 0.5]
print(f"oneven n met 0 < s(n) < 2√n: {len(onder)} stuks, allemaal priemkwadraat: {all(C.spf[n]**2 == n for n in onder)}; eerste {onder[:6]}")
# bovengrens op de lijst: s/n ≤ 1/3 + 3/n (p = 3); overige oneven samengestelde n met s(n)/n onder de p=3-rechte
boven3 = [n for n in SG if SG[n] > 0 and n not in C.SEMD and SG[n] <= 3 + n / 3]
print(f"oneven samengestelde n buiten de lijst onder/op de p=3-rechte: {len(boven3)} (bv. {boven3[:8]}) van {sum(1 for n in SG if SG[n]>0 and n not in C.SEMD)}")
# geometrie: in het (n, s)-vlak liggen alle lijstpunten op de hyperbolische waaier s = p + n/p; de 'Pell-coördinaat'
print("de puzzel als rechte in (σ, m): σ = m + 1 + 2f, dus f = (σ − m − 1)/2 — een identiteit, geen schatting")
