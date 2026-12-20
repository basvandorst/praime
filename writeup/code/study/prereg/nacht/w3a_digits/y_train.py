from laws import *
H = load("hist_train.txt"); H.update(load("hist_test.txt"))
P = load_pos("hist_train.txt"); P.update(load_pos("hist_test.txt")); P.update(load_pos("hist_32.txt"))
tz = tp = 0
for n in range(13, 31, 2):
    sz = sp = 0
    for i, z in pos_z(n, P[n]):
        if i >= 2: sz += z * z; sp += (i - 1) / n
    tz += sz; tp += sp
    print(n, "Y2 ratio %.3f" % (sz / sp))
print("Y2 pooled odd n 13..29: %.3f" % (tz / tp))
for lo, hi in ((16, 24), (25, 30)):
    rig = [rigidity(irr_w(H[n]), base_w(H[n], n), n) for n in range(lo, hi + 1)]
    bch = [b11_chi(irr_b(H[n]), base_b(H[n], n), n) for n in range(lo, hi + 1)]
    print(lo, hi, "R1 stat pooled %.3f" % (sum(x for x, d in rig) / sum(d for x, d in rig)), "B1 stat pooled %.3f" % (sum(x for x, d in bch) / sum(d for x, d in bch)))
for n in (29, 30):
    print(n, "R1 dof", rigidity(irr_w(H[n]), base_w(H[n], n), n)[1], "B1 dof", b11_chi(irr_b(H[n]), base_b(H[n], n), n)[1])
