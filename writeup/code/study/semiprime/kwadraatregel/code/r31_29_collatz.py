"""31-29 Collatz (1937): (n, totale stoptijd T(n)) voor priemen (zwart), lijst (kleur p) en overige oneven (lichtgrijs)."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
NN = C.mN
T = {1: 0}
def stop(n):
    pad = []
    while n not in T:
        pad.append(n); n = n // 2 if n % 2 == 0 else 3 * n + 1
    t = T[n]
    for k in reversed(pad): t += 1; T[k] = t
    return T[pad[0]] if pad else T[n]
for n in range(1, NN + 1): stop(n)
def teken(v, r):
    for n in range(3, NN + 1, 2):
        if n not in C.PRS and n not in C.SEMD: v.stip(n, T[n], r * 0.7, C.LICHT)
    for (a, b, m, p, q) in C.S: v.stip(m, T[m], r, C.kleur(p))
    for p in C.PR: v.stip(p, T[p], r, C.ZWART)
C.tweeluik('3129_collatz', teken, (0, 16000, 0, 290), (0, 700, 0, 150), r_uit=1.3, r_in=4.0)
# metingen
from r19_common import corr
def gem(A): return sum(T[n] for n in A) / len(A)
odd = range(3, NN + 1, 2)
print(f'gemiddelde T: priemen {gem(C.PR):.2f}, lijst {gem([r[2] for r in C.S]):.2f}, alle oneven {gem(odd):.2f}; heuristiek (Lagarias 1985) 3·ln n/ln(4/3) = 10.43·ln n: priemen {3/math.log(4/3)*sum(math.log(p) for p in C.PR)/len(C.PR):.2f}, lijst {3/math.log(4/3)*sum(math.log(r[2]) for r in C.S)/len(C.S):.2f}')
X = [T[p] + T[q] for (_, _, m, p, q) in C.S]; Y = [T[m] for (_, _, m, p, q) in C.S]
print(f'corr(T(m), T(p)+T(q)) over de lijst: {corr(X, Y):.3f}; corr(T(m), ln m): {corr([math.log(r[2]) for r in C.S], Y):.3f}; corr(T(p)+T(q), ln m): {corr([math.log(r[2]) for r in C.S], X):.3f}')
# residu na ln m
import statistics
mx = statistics.mean(Y); print(f'max T ≤ 15689: n = {max(range(1, NN+1), key=lambda n: T[n])}, T = {max(T[n] for n in range(1, NN+1))}')
