import sys
from math import log, exp
f = sys.argv[1]
ys, V = [], []
for line in open(f):
    w = line.split()
    if w[0] == 'Q': continue
    ys.append(int(w[0])); V.append(float(w[1]))
K = 0.0; cum = {}
for y, v in zip(ys, V):
    K += v; cum[y] = K
for Y in [100, 200, 400, 800, 1600, 3200, 6400, 10000]:
    print(Y, round(cum[Y], 4), round(cum[Y] / log(Y) ** 2, 4))
print("local slope d K / d(log^2 Y) between Y and 2Y")
for Y in [100, 200, 400, 800, 1600, 3200]:
    print(Y, round((cum[2 * Y] - cum[Y]) / (log(2 * Y) ** 2 - log(Y) ** 2), 4))
print("smooth U(H)")
for H in [50, 100, 200, 400, 800, 1600]:
    U = sum(v * exp(-y / H) for y, v in zip(ys, V))
    print(H, round(U, 4))
