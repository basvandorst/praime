"""Idee 4: b-census van alle rijen met pq <= X, vergeleken met Hardy-Littlewood-gewichten."""
import math, sys, time, bisect
sys.path.insert(0, '.')
from r14_common import zeef, rijen_pqfb
t0 = time.time(); X = 10**6
s = zeef(X); P = [i for i in range(3, X+1) if s[i]]
# tel per b: paren (p, p+2b) met p(p+2b) <= X
cnt = {}
for b in range(1, 41):
    c = 0
    for p in P:
        q = p + 2*b
        if p*q > X: break
        if q <= X and s[q]: c += 1
    cnt[b] = c
def w(b):
    r = 1.0; x = b; l = 3
    while x % 2 == 0: x //= 2
    while l*l <= x:
        if x % l == 0:
            r *= (l-1)/(l-2)
            while x % l == 0: x //= l
        l += 2
    if x > 1: r *= (x-1)/(x-2)
    return r
print(f"rijen met pq ≤ {X}: aantal priemparen (p, p+2b) per b, HL-gewicht w(b), verhouding count/w (verwacht ~constant voor kleine b)")
ratios = []
for b in range(1, 41):
    ratios.append(cnt[b]/w(b))
    print(f"  b={b:2d}: {cnt[b]:6d}  w={w(b):.3f}  count/w={cnt[b]/w(b):8.1f}" + ("   <- maker" if b in (1,2,3,4,5,9) else ""))
import statistics
print(f"  spreiding van count/w: mediaan {statistics.median(ratios):.1f}, min {min(ratios):.1f}, max {max(ratios):.1f}; zonder gewicht: min {min(cnt.values())}, max {max(cnt.values())}")
print(f"  populairste b's: {sorted(cnt, key=lambda b: -cnt[b])[:6]}; de maker koos b = 1, 2, 5, 4, 3, 9, 4 (gewichten {[round(w(b),2) for b in (1,2,5,4,3,9,4)]})")
print(f"tijd {time.time()-t0:.1f}s")
