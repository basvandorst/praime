"""Ronde 17, idee 10 (aanvulling): hoeveel rijen pq <= 10^4 hebben d = f - ceil(sqrt(m)) <= 2; positie van de makerrijen."""
import sys, math; sys.path.insert(0, '.')
from r14_common import priemen, RIJEN, ontbind_semipriem
P = [p for p in priemen(10**4 // 3 + 1) if p > 2]
rows = []
for i, p in enumerate(P):
    for q in P[i+1:]:
        m = p*q
        if m > 10**4: break
        f = (p+q)//2; d = f - math.isqrt(m-1) - 1 if math.isqrt(m)**2 != m else f - math.isqrt(m)
        rows.append((m, f, (q-p)//2, d))
tot = len(rows)
for dd in (0, 1, 2, 5, 10):
    print(f"pq <= 10^4: {tot} rijen; d <= {dd}: {sum(r[3] <= dd for r in rows)} ({100*sum(r[3] <= dd for r in rows)/tot:.1f} %)")
print("Makerrijen (m, f, b, d):", [(m, f, b, d) for (m, f, b, d) in rows if m*m in dict(RIJEN)])
rows.sort(key=lambda r: r[0])
rk = {m: i for i, (m, f, b, d) in enumerate(rows)}
print("Eerste-stap-rijen (d = 0) met pq <= 300:", [(m, f, b) for (m, f, b, d) in rows if d == 0 and m <= 300])
d0 = sum(r[3] == 0 for r in rows); print(f"d = 0 totaal pq <= 10^4: {d0}; d <= 2 totaal: {sum(r[3] <= 2 for r in rows)}")
