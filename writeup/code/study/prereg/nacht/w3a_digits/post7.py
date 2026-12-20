from laws import *
from eval_laws2 import read_big, baselines
H = load("hist_train.txt"); H.update(load("hist_test.txt")); H.update(load("hist_32.txt"))
data = {}
for n in range(10, 34):
    if n in (31, 33):
        _, N, D = read_big("big_%d.txt" % n); ci = D["W"]; cb, _ = baselines(n)
    else:
        ci, cb = irr_w(H[n]), base_w(H[n], n)
    N = sum(ci.values()); T = sum(cb.values())
    row = {}
    for w in (3, 5, 7, 9, 11):
        e = N * cb[w] / T
        if e > 0: row[w] = (ci.get(w, 0) / e - 1, sqrt(2 / e))
    data[n] = row
for r in range(8):
    print("n%%8=%d" % r, "  ".join("n%d: w5 %+.3f(%.3f) w7 %+.3f(%.3f) w9 %+.3f" % (n, data[n][5][0], data[n][5][1], data[n][7][0], data[n][7][1], data[n][9][0]) for n in range(10, 34) if n % 8 == r))
