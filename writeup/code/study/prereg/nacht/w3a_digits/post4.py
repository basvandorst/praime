from laws import *
from eval_laws2 import read_big, baselines
H = load("hist_train.txt"); H.update(load("hist_test.txt")); H32 = load("hist_32.txt")
rows = []
def stats(n, ci, cb):
    N = sum(ci.values()); T = sum(cb.values())
    mb = sum(w * v for w, v in cb.items()) / T
    vb = sum(w * w * v for w, v in cb.items()) / T - mb ** 2
    mi = sum(w * v for w, v in ci.items()) / N
    zm = (mi - mb) / sqrt(vb / N)
    k4b = sum((w - mb) ** 2 * v for w, v in cb.items()) / T
    k4i = sum((w - mb) ** 2 * v for w, v in ci.items()) / N
    m4b = sum((w - mb) ** 4 * v for w, v in cb.items()) / T
    zv = (k4i - k4b) / sqrt((m4b - k4b ** 2) / N)
    x, d = rigidity(ci, cb, n)
    print("%2d  z_mean %+6.2f  z_var %+6.2f   mid chi2/dof %.2f  (dof %d)" % (n, zm, zv, x / max(d, 1), d))
for n in range(16, 31):
    stats(n, irr_w(H[n]), base_w(H[n], n))
stats(32, irr_w(H32[32]), base_w(H32[32], 32))
for n in (31, 33):
    _, N, D = read_big("big_%d.txt" % n)
    W, B = baselines(n)
    stats(n, D["W"], W)
