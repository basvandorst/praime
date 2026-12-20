"""Vorm 18: Lissajous/fase-beeld x = sin(2πa/ℓ), y = sin(2πb/ℓ) voor ℓ = 6 en 30 (Lissajous 1857, Bowditch 1815):
het veld wordt een eindige puntenwolk van restklassen; stipoppervlak ∝ aantal."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
def wolk(l):
    T = {}
    for a, b, m, p, q in C.S:
        k = (round(math.sin(2 * math.pi * a / l), 9), round(math.sin(2 * math.pi * b / l), 9))
        T[k] = T.get(k, 0) + 1
    return T
W6, W30 = wolk(6), wolk(30)
def mogelijk(l): return len({round(math.sin(2 * math.pi * k / l), 9) for k in range(l)}) ** 2
print(f"ℓ=6: {len(W6)} bezette posities van {mogelijk(6)} mogelijke; aantallen: {sorted(W6.items())}")
print(f"ℓ=30: {len(W30)} bezette posities van {mogelijk(30)} mogelijke; grootste {max(W30.values())}, kleinste {min(W30.values())}")
leeg30 = [(x, y) for x in {k[0] for k in W30} for y in {k[1] for k in W30} if (x, y) not in W30]
print(f"  lege posities op het 15×15-raster: {len(leeg30)}; waaronder (0,0): {(0.0, 0.0) not in W30}")
# welke lege posities: x = y = 0 kan niet (a ≡ b ≡ 0 mod 15 → p, q deelbaar door 3 en 5)
OFF = 2.6
def teken(v, r):
    fijn = v.x1 - v.x0 < 2
    for (T, ox) in ((W6, 0.0), (W30, OFF)):
        if fijn and ox == 0.0: continue
        v.lijn(ox - 1.05, 0, ox + 1.05, 0, C.RASTER); v.lijn(ox, -1.05, ox, 1.05, C.RASTER)
        for (x, y), n in sorted(T.items(), key=lambda t: -t[1]):
            v.stip(ox + x, y, r * (0.6 + math.sqrt(n) / 4), (60, 90, 170) if n > 1 else (200, 60, 40))
            if fijn and v.binnen(ox + x, y): v.tekst(ox + x + 0.012, y + 0.035, n, C.ZWART, 2)
    if not fijn:
        v.tekst(-1.0, 1.1, 6, C.ZWART, 3); v.tekst(OFF - 1.0, 1.1, 30, C.ZWART, 3)
BX = (OFF - 0.47, OFF + 0.47, -0.47, 0.47)
C.tweeluik('3118_lissajous', teken, (-1.2, OFF + 1.2, -1.2, 1.25), BX, W=900, H=430, r_uit=3.0, r_in=10.0)
v2 = C.View(*BX, W=900, H=900); teken(v2, 10.0); v2.save(C.OUT + '3118_lissajous_in.png')
print(f"tijd {time.time()-t0:.1f}s")
