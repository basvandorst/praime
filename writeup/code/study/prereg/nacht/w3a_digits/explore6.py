from hist import *
from math import sqrt
H = load("hist_train.txt")
for n in range(8, 25):
    S, I, M = H[n]["S"], H[n]["I"], H[n]["M"]
    rsI = sum(v * (-1) ** b for (w, b), v in I.items()); N = sum(I.values())
    rsS = sum(v * (-1) ** b for (w, b), v in S.items()); tS = sum(S.values())
    rsM = sum(v * (-1) ** b for (w, b), v in M.items())
    print(n, N, rsI, "%.3f" % (rsS * N / tS), rsS, "z=%.2f" % ((rsI - rsS * N / tS) / sqrt(N)), "rsI/2^(n/2)=%.3f" % (rsI / 2 ** (n / 2)), "rsM", rsM, "%.3f" % (rsM / 2 ** (n / 2)))
