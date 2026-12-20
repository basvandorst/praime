"""31-23 Farey-raster: breuken p/q (x = p/q, y = q) van de Farey-rij F_541 met de lijstbreuken gekleurd; Ford-holtes als hyperbolen."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
Q = 541
# Farey-rij van orde 541 in (0,1): alle p/q met ggd=1, q ≤ 541
far = [(a / b, b) for b in range(2, Q + 1) for a in range(1, b) if math.gcd(a, b) == 1]
lijst = [(p / q, q, p) for (_, _, m, p, q) in C.S if q <= Q]
def teken(v, r):
    for x, y in far: v.stip(x, y, 0.5 if r < 2 else 1.2, C.RASTER)
    if r > 2:   # Ford-holtes: |x − a/b| < 1/(b q) is leeg → randen q = 1/(b|x−a/b|) voor kleine b
        for b in range(1, 8):
            for a in range(0, b + 1):
                if math.gcd(a, b) != 1: continue
                for s in (-1, 1):
                    for i in range(1, 400):
                        y = 2 + i * (Q / 400); x = a / b + s / (b * y)
                        v.stip(x, y, 0.5, (170, 170, 220))
    for x, y, p in lijst: v.stip(x, y, r, C.kleur(p))
C.tweeluik('3123_farey', teken, (0, 1, 0, Q + 5), (0.30, 0.37, 0, Q + 5), r_uit=1.6, r_in=4.0)
# meting: Farey-buren van lijstbreuken in F_541 — hoe vaak is de buur ook een lijstbreuk? vergelijk met aandeel
far_s = sorted(far); idx = {f: i for i, f in enumerate(far_s)}
Lset = {(p / q, q) for (_, _, m, p, q) in C.S if q <= Q}
buur_l = 0; tot = 0
for f in Lset:
    i = idx[f]
    for j in (i - 1, i + 1):
        if 0 <= j < len(far_s): tot += 1; buur_l += far_s[j] in Lset
print(f'|F_541 ∩ (0,1)| = {len(far)}; lijstbreuken met q ≤ 541: {len(lijst)} ({len(lijst)/len(far)*100:.2f}%)')
print(f'Farey-buren van lijstbreuken die zelf lijstbreuk zijn: {buur_l} van {tot} ({buur_l/tot*100:.2f}%) tegen basisaandeel {len(lijst)/len(far)*100:.2f}%')
# decielen in x
from collections import Counter
dec = Counter(int(10 * x) for x, _, _ in lijst); print('lijstbreuken per x-deciel', [dec[i] for i in range(10)])
decf = Counter(int(10 * x) for x, _ in far); print('F_541 per x-deciel', [decf[i] for i in range(10)])
