"""31-24 Zeckendorf-bitraster: n ≤ 15 689 op (rang hoge 10 Fibonacci-bits, rang lage 10 bits); priem zwart, lijst kleur(p), overige oneven lichtgrijs."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
F = [1, 2]
while F[-1] < 20000: F.append(F[-1] + F[-2])
def zeck(n):
    bits = 0
    for i in range(len(F) - 1, -1, -1):
        if F[i] <= n: bits |= 1 << i; n -= F[i]
    return bits
B = 10                                   # lage 10 bits = F_2..F_11 (1..89), som < 144
fib_words = [w for w in range(1 << B) if w & (w >> 1) == 0]   # 144 Fibbinary-woorden
rang = {w: i for i, w in enumerate(fib_words)}                 # rang = waarde (Zeckendorf telt op volgorde)
NN = C.mN
cel = {}
for n in range(1, NN + 1):
    z = zeck(n); lo = z & ((1 << B) - 1); hi = z >> B
    cel[(rang[lo], rang[hi])] = n
def kleur_n(n):
    if n in C.PRS or n == 2: return C.ZWART
    if n in C.SEMD: return C.kleur(C.SEMD[n][3])
    return C.LICHT if n % 2 else None
def teken(v, r):
    for (x, y), n in cel.items():
        c = kleur_n(n)
        if c: v.vak(x, y, 1, 1, c)
    if r > 3:
        for (x, y), n in cel.items():
            if v.binnen(x + 0.5, y + 0.5) and n % 2: v.tekst(x + 0.08, y + 0.9, str(n), (90, 90, 90) if kleur_n(n) == C.LICHT else C.WIT, 1)
C.tweeluik('3124_zeckendorf', teken, (0, 144, 0, 144), (0, 24, 0, 24), r_uit=1, r_in=4)
# meting: Zeckendorf eindigt op F_2 = 1 (bit 0) ↔ {nφ} in een interval van lengte 1/φ² ≈ 0.382
phi = (1 + 5 ** .5) / 2
odd = [n for n in range(3, NN + 1, 2)]
f_all = sum(1 for n in odd if zeck(n) & 1) / len(odd)
f_pr = sum(1 for p in C.PR if zeck(p) & 1) / len(C.PR)
f_l = sum(1 for r in C.S if zeck(r[2]) & 1) / len(C.S)
pc_pr = sum(bin(zeck(p)).count('1') for p in C.PR) / len(C.PR); pc_l = sum(bin(zeck(r[2])).count('1') for r in C.S) / len(C.S)
pc_odd = sum(bin(zeck(n)).count('1') for n in odd) / len(odd)
print(f'cellen gevuld {len(cel)} van 144x144; aandeel met Zeckendorf-bit F_2=1: oneven {f_all:.4f}, priemen {f_pr:.4f}, lijst {f_l:.4f}, 1/φ² = {1/phi**2:.4f}')
print(f'gemiddeld aantal Zeckendorf-termen: oneven {pc_odd:.3f}, priemen {pc_pr:.3f}, lijst {pc_l:.3f}')
print(f'binair ter vergelijking: gemiddeld popcount priemen {sum(bin(p).count("1") for p in C.PR)/len(C.PR):.3f}, lijst {sum(bin(r[2]).count("1") for r in C.S)/len(C.S):.3f}, oneven {sum(bin(n).count("1") for n in odd)/len(odd):.3f}')
