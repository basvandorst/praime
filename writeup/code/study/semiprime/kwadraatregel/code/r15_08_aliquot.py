"""Idee 8: aliquot-stap s(m) = sigma(m) - m = 2f+1 voor m = pq; banen van de rijen; census 2f+1 priem."""
import math, sys, time, bisect
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, zeef
t0 = time.time()
def sigma(m):
    s = 0; d = 1
    while d*d <= m:
        if m % d == 0: s += d + (m//d if d*d != m else 0)
        d += 1
    return s
print("aliquot-baan van √n (s(m) = σ(m) − m; eerste stap = 2f+1):")
for n, p, q, f, b in rijen_pqfb():
    m = p*q; pad = [m]
    while pad[-1] > 1 and len(pad) < 60:
        nxt = sigma(pad[-1]) - pad[-1]
        if nxt in pad: pad.append(nxt); break
        pad.append(nxt)
    assert pad[1] == 2*f+1
    print(f"  {' → '.join(map(str, pad))}   (lengte {len(pad)-1}, 2f+1 = {2*f+1} {'priem' if sigma(2*f+1) == 2*f+2 else 'samengesteld'})")
X = 10**6; s = zeef(2*X); P = [i for i in range(3, X+1) if s[i]]
cnt = tot = 0; lnsum = 0.0
for i, p in enumerate(P):
    if p*p > X: break
    j = bisect.bisect_right(P, X//p)
    for q in P[i+1:j]:
        tot += 1; v = p+q+1
        if s[v]: cnt += 1
        lnsum += 2/math.log(v)
print(f"census rijen met pq ≤ {X}: 2f+1 = p+q+1 priem in {cnt}/{tot} = {cnt/tot:.4f}; basislijn oneven getal van die grootte 2/ln: {lnsum/tot:.4f}; verhouding {cnt/tot/(lnsum/tot):.3f}")
# verklaring: p+q+1 mod 3: p,q ∉ {3}: p+q ≡ 0 of ±2·... tel restklasse-effect
mod3 = {}
for i, p in enumerate(P[1:200]):
    for q in P[i+2:200]:
        mod3[(p+q+1) % 3] = mod3.get((p+q+1) % 3, 0) + 1
print(f"  restklassen van p+q+1 mod 3 (p,q>3): {mod3} -> geen uitsluiting, dus ≈ basislijn verwacht")
print(f"tijd {time.time()-t0:.1f}s")
