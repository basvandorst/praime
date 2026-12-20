from laws import *
from eval_laws2 import read_big, baselines
H = load("hist_test.txt"); H32 = load("hist_32.txt")
def prof(n, ci, cb):
    N = sum(ci.values()); T = sum(cb.values()); fpc = 1 - N / T
    out = []
    for w in sorted(cb):
        e = N * cb[w] / T
        if e < 20: continue
        out.append("%d:%+.1f" % (w, (ci.get(w, 0) - e) / sqrt(e * fpc)))
    print(n, " ".join(out))
for n in range(25, 31): prof(n, irr_w(H[n]), base_w(H[n], n))
prof(32, irr_w(H32[32]), base_w(H32[32], 32))
for n in (31, 33):
    _, N, D = read_big("big_%d.txt" % n); W, B = baselines(n); prof(n, D["W"], W)
