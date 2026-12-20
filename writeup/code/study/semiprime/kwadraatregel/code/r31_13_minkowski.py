"""Vorm 13: Minkowski-ruit. (a,b) als (tijd, plaats); a²−b² = m is de eigen-tijd-hyperbool (Minkowski 1908);
lichtkegelcoördinaten p = a−b, q = a+b; op de hyperbool a²−b²=m liggen precies de ontbindingen van m (Fermat 1643)."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
RIJEN = [15, 21, 39, 65, 91, 115, 209]
# meting: roosterpunten (a,b), a>b≥0, op a²−b²=m voor de puzzelrijen en voor de hele lijst
def punten_op_hyperbool(m):
    return [(a, b) for b in range(0, (m + 1) // 2) for a in [math.isqrt(m + b * b)] if a * a == m + b * b]
tel = {m: punten_op_hyperbool(m) for m in RIJEN}
for m in RIJEN: print(f"m={m}: punten op a²−b²=m: {tel[m]}")
# voor de hele lijst: aantal punten = aantal delerparen = 2 (want pq met p<q beide priem) — snel via ontbinding
alle2 = all(len(punten_op_hyperbool(m)) == 2 for (_, _, m, _, _) in C.S[:400])
print("eerste 400 lijstgetallen: elke hyperbool draagt precies 2 roosterpunten:", alle2)
# rapiditeit θ = artanh(b/a) = ½ ln(q/p): verdeling
th = [0.5 * math.log(q / p) for (_, _, _, p, q) in C.S]
print(f"rapiditeit θ=½ln(q/p): min {min(th):.3f}, mediaan {sorted(th)[len(th)//2]:.3f}, max {max(th):.3f}")
# meting 2: breedte van de hyperbolische strook 9 < a²−b² ≤ m_N bij gegeven b: √(m_N+b²) − √(9+b²) ≈ m_N/(2b)
for b in (10, 100, 300, 1000): print(f"  b={b}: strookbreedte in a = {math.sqrt(C.mN+b*b)-math.sqrt(9+b*b):.2f} (≈ m_N/2b = {C.mN/(2*b):.2f})")
# triviale punten ((m+1)/2,(m−1)/2) liggen op de rechte a − b = 1 (p = 1): de 'rand' van de lichtkegel
def hyperbool(v, m, c, dik):
    bmax = v.y1
    b = 0.0; stap = (v.x1 - v.x0) / 1800
    while b <= bmax:
        a = math.sqrt(m + b * b)
        if a > v.x1: break
        v.stip(a, b, dik, c); b += stap
def teken(v, r):
    v.lijn(0, 0, v.x1, v.x1, C.RASTER)                    # lichtkegel a = b
    v.lijn(1, 0, v.x1, v.x1 - 1, C.LICHT)                 # p = 1: de triviale punten
    hyperbool(v, C.mN, (200, 40, 40), 1.0)                 # buitenrand: a²−b² = m_N
    hyperbool(v, 9, (200, 40, 40), 1.0)                    # binnenrand: a²−b² = 9
    for a, b, m, p, q in C.S: v.stip(a, b, r, C.kleur(p))
    for i, m in enumerate(RIJEN):
        hyperbool(v, m, C.ZWART, 0.5 if v.x1 > 100 else 1.0)
        for (a, b) in tel[m]:
            v.stip(a, b, r + 3, C.ZWART); v.stip(a, b, r + 1.5, (255, 230, 60))
        if v.x1 <= 100:
            a0, b0 = tel[m][0]; v.tekst(a0 + 0.6, b0 + 1.6, m, C.ZWART, 2)
C.tweeluik('3113_minkowski', teken, (0, 300, 0, 300), (0, 60, 0, 60), r_uit=1.3, r_in=5.0)
print(f"tijd {time.time()-t0:.1f}s")
