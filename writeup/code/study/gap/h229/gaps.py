"""h229 P7: why location is polylog at d=1 and not at d=2.
The three-distance theorem gives the sorted {alpha t} exactly 3 distinct gap lengths, which is
what Euclid exploits.  Same modulus, same N, linear vs quadratic Taylor part, exact integers."""
import json, math
from math import isqrt

def piece(Y, theta, d=2):
    x0 = int(round(Y ** theta))
    return x0, max(int((x0 ** (d + 2) / Y) ** (1.0 / (d + 1))), 4)

def gapcount(vals, q):
    """distinct gap lengths of the sorted residues on the circle Z/q (exact integers)"""
    v = sorted(set(vals))
    gaps = {v[i + 1] - v[i] for i in range(len(v) - 1)}
    gaps.add(q - v[-1] + v[0])
    return len(gaps), len(v)

rows = []
for Y, th in [(10**8, 0.42), (10**8, 0.5), (10**10, 0.42), (10**10, 0.5),
              (10**12, 0.5), (10**14, 0.5)]:
    x0, ell = piece(Y, th)
    A, B, C, q = Y, -Y * x0, Y * x0 * x0, x0 ** 3
    N = ell
    lin = [(B * t + C) % q for t in range(N)]          # d = 1 Taylor part, same q
    quad = [(A * t * t + B * t + C) % q for t in range(N)]
    g1, n1 = gapcount(lin, q)
    g2, n2 = gapcount(quad, q)
    rows.append(dict(Y=Y, theta=th, x0=x0, N=N, gaps_linear=g1, gaps_quadratic=g2,
                     distinct_lin=n1, distinct_quad=n2, ratio=g2 / N))
    print(f"Y=1e{round(math.log10(Y))} th={th}: N={N:6d} | distinct gaps: "
          f"linear={g1:2d}  quadratic={g2:6d}  (quad/N={g2/N:.3f})", flush=True)

# growth of the quadratic gap count in N, on one piece
Y, th = 10**14, 0.5
x0, ell = piece(Y, th)
A, B, C, q = Y, -Y * x0, Y * x0 * x0, x0 ** 3
xs, ys = [], []
n = 64
while n <= ell:
    quad = [(A * t * t + B * t + C) % q for t in range(n)]
    g, _ = gapcount(quad, q)
    xs.append(math.log(n)); ys.append(math.log(g))
    print(f"  N={n:6d} -> gaps={g:6d}  gaps/N={g/n:.3f}", flush=True)
    n *= 2
k = len(xs); mx = sum(xs)/k; my = sum(ys)/k
slope = sum((a-mx)*(b-my) for a, b in zip(xs, ys)) / sum((a-mx)**2 for a in xs)
print(f"\nslope d log(#gaps)/d log N = {slope:.4f}   (three-distance would be 0)")
json.dump(dict(rows=rows, growth_slope=slope), open("gaps.json", "w"), indent=1)
