"""Idee 3: spreidingsdynamica T(m) = u+v over het strakste delerpaar; en idee 2(a): F(m)=T(m)/2.
Stelling: elke baan met m>=5 eindigt in de 2-cykel {5,6}; 1,2,3,4 -> 4."""
import math, sys, time
from array import array
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import RIJEN, ontbind_semipriem

N = 10**6
t0 = time.time()
ld = array('I', [1]) * (N + 1)          # grootste deler <= sqrt(m)
for d in range(2, math.isqrt(N) + 1):
    for m in range(d*d, N+1, d): ld[m] = d
T = array('I', [0]) * (N + 1)
for m in range(1, N+1): T[m] = ld[m] + m // ld[m]
print(f"tabel tot {N}: {time.time()-t0:.1f}s")

# stelling controleren
viol = [m for m in range(5, N+1) if not (5 <= T[m] <= m+1)]
prim_eq = all((T[m] == m+1) == (ld[m] == 1) for m in range(5, N+1))
comp_lt = all(T[m] < m for m in range(5, N+1) if ld[m] > 1)
print(f"5<=T(m)<=m+1 voor alle 5<=m<=N: {not viol}; T(m)=m+1 <=> priem: {prim_eq}; T(m)<m voor samengesteld: {comp_lt}")

# diepten: aantal stappen tot in {5,6} (of tot 4)
diepte = array('i', [-1]) * (N + 1)
diepte[4] = 0; diepte[5] = 0; diepte[6] = 0
for m in range(1, N+1):
    if diepte[m] >= 0: continue
    pad = []; x = m
    while diepte[x] < 0 and x <= N:
        pad.append(x); x = T[x]
    base = diepte[x] if x <= N else None
    assert base is not None
    for i, y in enumerate(reversed(pad)): diepte[y] = base + i + 1
eind4 = [m for m in range(1, N+1) if diepte[m] >= 0 and (lambda x: x)(m) and m in (1,2,3,4)]
# welke m eindigen in 4?
def eindpunt(m):
    while m not in (4, 5, 6): m = T[m]
    return m
naar4 = [m for m in range(1, 200) if eindpunt(m) == 4]
print(f"eindigen in vast punt 4: {naar4} (alle andere m<=N in de cykel 5<->6: {all(eindpunt(m) in (5,6) for m in range(5, N+1, 997))} op steekproef)")
print("banen van de puzzelrijen (sqrt n -> 2f -> ...):")
for n, f in RIJEN:
    m = math.isqrt(n); pad = [m]
    while pad[-1] not in (5, 6): pad.append(T[pad[-1]])
    print(f"  {' -> '.join(map(str, pad))}   diepte {diepte[m]}")
# recorddiepten
rec = []; best = -1
for m in range(1, N+1):
    if diepte[m] > best: best = diepte[m]; rec.append((m, best))
print("recorddiepten (m, diepte):", rec)
# gemiddelde diepte per decade vs log2
for k in range(1, 7):
    lo, hi = 10**(k-1), 10**k
    g = sum(diepte[m] for m in range(lo, hi)) / (hi - lo)
    print(f"  10^{k-1}..10^{k}: gemiddelde diepte {g:.2f}, log2(m)~{math.log2(math.sqrt(lo*hi)):.2f}, verhouding {g/math.log2(math.sqrt(lo*hi)):.3f}")
# verdeling van diepten
from collections import Counter
c = Counter(diepte[m] for m in range(1, N+1))
print("verdeling diepten tot N:", sorted(c.items()))
print(f"tijd {time.time()-t0:.1f}s")
