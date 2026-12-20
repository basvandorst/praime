from collections import defaultdict
fr = defaultdict(lambda: [0, 0])
for fn, lo in (('pent_train.txt', 30), ('pent_samp_train.txt', 100)):
    with open(fn) as fh:
        for line in fh:
            n, a, b, c, r, c1, c2 = map(int, line.split())
            if r < 0 or n < lo: continue
            fr[n][r % 2] += 1
def fit(pts):
    sw = sx = sy = sxx = sxy = 0.0
    for x, y, w in pts:
        sw += w; sx += w * x; sy += w * y; sxx += w * x * x; sxy += w * x * y
    det = sw * sxx - sx * sx
    L = (sxx * sy - sx * sxy) / det; c = (sw * sxy - sx * sy) / det
    varL = sxx / det
    return L, c, varL ** .5
for res in range(8):
    for lo in (30, 60, 100):
        pts = []
        for n, v in fr.items():
            if n % 8 != res or n < lo: continue
            s = sum(v); p = v[1] / s
            pts.append((1.0 / n, p, s / max(p * (1 - p), 1e-3)))
        L, c, se = fit(pts)
        resid = sum(w * (y - L - c * x) ** 2 for x, y, w in pts) / max(1, len(pts) - 2)
        print(res, lo, 'L=%.4f +- %.4f c=%.2f chi2/dof=%.2f' % (L, se, c, resid), end=' || ')
    print()
