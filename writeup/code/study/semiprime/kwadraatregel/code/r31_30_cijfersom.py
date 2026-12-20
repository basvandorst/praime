"""31-30 Cijfersom en Hamming-gewicht: cel (s₁₀(n), popcount(n)); linkerhelft priemen (zwart), rechterhelft lijst (kleur p)."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from collections import defaultdict
def s10(n): return sum(map(int, str(n)))
def pc(n): return bin(n).count('1')
cel = defaultdict(lambda: ([], []))
for p in C.PR: cel[(s10(p), pc(p))][0].append((p, C.ZWART))
for (a, b, m, p, q) in sorted(C.S, key=lambda r: (r[3], r[2])): cel[(s10(m), pc(m))][1].append((m, C.kleur(p)))
def teken(v, r):
    for s in range(1, 50): v.lijn(s, 0, s, 15, C.RASTER)
    for k in range(1, 15): v.lijn(0, k, 50, k, C.RASTER)
    for (s, k), (P, L) in cel.items():
        for half, pts in ((0, P), (1, L)):
            if not pts: continue
            g = max(1, math.ceil(math.sqrt(len(pts))))
            for i, (n, c) in enumerate(pts):
                v.stip(s + half * 0.5 + ((i % g) + 0.5) / g * 0.46 + 0.02, k + ((i // g) + 0.5) / g * 0.92 + 0.04, r, c)
C.tweeluik('3130_cijfersom', teken, (1, 46, 0.5, 14.5), (12, 20, 4.5, 9.5), r_uit=0.5, r_in=3.0)
from r19_common import corr
Pm = [r[2] for r in C.S]
print(f'corr(cijfersom, popcount): priemen {corr([s10(p) for p in C.PR], [pc(p) for p in C.PR]):.3f}, lijst {corr([s10(m) for m in Pm], [pc(m) for m in Pm]):.3f}')
print(f'negenproef s(m) ≡ s(p)·s(q) (mod 9) voor alle lijstgetallen: {all(s10(m) % 9 == (s10(p) * s10(q)) % 9 for (_, _, m, p, q) in C.S)}')
print(f'corr(popcount m, popcount p + popcount q): {corr([pc(m) for m in Pm], [pc(p) + pc(q) for (_, _, m, p, q) in C.S]):.3f}; gemiddeld popcount m {sum(pc(m) for m in Pm)/len(Pm):.2f}, p+q-som {sum(pc(p)+pc(q) for (_,_,m,p,q) in C.S)/len(C.S):.2f}')
# Mauduit–Rivat (2010): s(p) is gelijkverdeeld mod 2 langs de priemen (binair: Thue–Morse langs priemen)
print(f'aandeel oneven cijfersom: priemen {sum(s10(p) % 2 for p in C.PR)/len(C.PR):.3f}, lijst {sum(s10(m) % 2 for m in Pm)/len(Pm):.3f}; aandeel oneven popcount: priemen {sum(pc(p) % 2 for p in C.PR)/len(C.PR):.3f}, lijst {sum(pc(m) % 2 for m in Pm)/len(Pm):.3f}')
print(f'cijfersom deelbaar door 3 (onmogelijk voor priemen > 3 en voor lijst zonder 3): priemen {sum(1 for p in C.PR if s10(p) % 3 == 0)}, lijst {sum(1 for m in Pm if s10(m) % 3 == 0)} (= aantal met p = 3: {sum(1 for r in C.S if r[3] == 3)})')
# Newman 1969 / Coquet 1983: drievouden hebben een overschot aan even popcount; priemen mijden drievouden en erven dus het omgekeerde
odd = range(3, C.mN + 1, 2); cop = [n for n in odd if n % 3 and n % 5]
fo = sum(pc(n) % 2 for n in odd) / len(odd); fc = sum(pc(n) % 2 for n in cop) / len(cop); fp = sum(pc(p) % 2 for p in C.PR) / len(C.PR)
print(f'oneven popcount: alle oneven {fo:.4f}, oneven zonder factor 3 en 5 {fc:.4f}, priemen {fp:.4f} (z t.o.v. 1/2: {(fp-.5)/(.5/len(C.PR)**.5):.1f}σ; t.o.v. {fc:.3f}: {(fp-fc)/(.5/len(C.PR)**.5):.1f}σ) — Newman-fenomeen, geen priemkenmerk')
