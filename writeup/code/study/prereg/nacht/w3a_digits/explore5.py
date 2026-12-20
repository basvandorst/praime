from hist import *
H = load("hist_train.txt")
R = load("rk_train.txt")
def chi2_vs(n, ref, key, m):
    I = H[n]["I"]
    cs, ci = classes(ref, KEYS[key], m), classes(I, KEYS[key], m)
    tS, tI = sum(cs.values()), sum(ci.values())
    corr = 1 - tI / tS
    x = d = 0
    for r in cs:
        e = tI * cs[r] / tS
        if e > 0: x += (ci[r] - e) ** 2 / e; d += 1
    return x / corr, d - 1
for key in ("b11", "w", "runs"):
    for m in (2, 3, 4, 6):
        print(key, m)
        for lab in ["S"] + ["R%d" % k for k in range(1, 9)]:
            row = []; tx = td = 0
            for n in range(12, 25):
                ref = H[n]["S"] if lab == "S" else R[n][lab]
                x, d = chi2_vs(n, ref, key, m)
                row.append("%5.2f" % (x / max(d, 1))); tx += x; td += d
            print("   %3s" % lab, " ".join(row), " pooled %.3f" % (tx / td))
