import math, statistics as st
from hull_dirs import analyse
from math import isqrt
N0 = 100000000
vals = {'N': [], 'N+1/2': [], 'N+1/4': []}
onc = []
for N in range(N0, N0 + 300):
    f0, _ = analyse(16 * N); vals['N'].append(f0 / N ** (1/3))
    f1, _ = analyse(16 * N + 8); vals['N+1/2'].append(f1 / (N + 0.5) ** (1/3))
    f2, _ = analyse(16 * N + 4); vals['N+1/4'].append(f2 / (N + 0.25) ** (1/3))
    # lattice points on the circle x^2 + y^2 = N
    c = 0
    for x in range(0, isqrt(N) + 1):
        y2 = N - x * x; y = isqrt(y2)
        if y * y == y2: c += 1
    onc.append(c)
for k, v in vals.items():
    print(k, "mean %.4f se %.4f" % (st.mean(v), st.stdev(v) / math.sqrt(len(v))))
print("mean #(x>=0 points on circle) %.3f; fraction of N with points %.3f" % (st.mean(onc), sum(1 for c in onc if c) / len(onc)))
