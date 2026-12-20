import json, math
from collections import defaultdict
fr = defaultdict(lambda: [0, 0])
for fn, lo in (('pent_train.txt', 41), ('pent_samp_train.txt', 100)):
    for line in open(fn):
        n, a, b, c, r, c1, c2 = map(int, line.split())
        if r < 0 or n < lo or n % 2 == 0: continue
        bad = sum(1 for e in (a, b, c) if e % 4 not in (0, n % 4))
        s = 1 if n % 8 in (1, 7) else -1
        fr[(s, bad, n)][r % 2] += 1
out = {}
for s in (1, -1):
    for bad in (1, 2, 3):
        pts = []
        for (ss, bb, n), v in fr.items():
            if ss != s or bb != bad: continue
            N = sum(v); y = s * (v[1] / N - 0.5)
            pts.append((1.0 / n, y, N / 0.25))
        sw = sum(w for x, y, w in pts); sx = sum(w * x for x, y, w in pts); sy = sum(w * y for x, y, w in pts)
        sxx = sum(w * x * x for x, y, w in pts); sxy = sum(w * x * y for x, y, w in pts)
        det = sw * sxx - sx * sx
        L = (sxx * sy - sx * sxy) / det; c = (sw * sxy - sx * sy) / det
        chi = sum(w * (y - L - c * x) ** 2 for x, y, w in pts) / (len(pts) - 2)
        x0 = 1 / 360
        var = chi * (sxx - 2 * x0 * sx + x0 * x0 * sw) / det
        out['%d,%d' % (s, bad)] = {'L': L, 'c': c, 'chi2dof': chi, 'pred360': L + c * x0, 'sd_pred360': math.sqrt(var)}
        print(s, bad, 'bias L=%.4f c=%.2f chi2dof=%.2f pred@360=%.4f sd=%.4f' % (L, c, chi, L + c * x0, math.sqrt(var)))
json.dump(out, open('bfit.json', 'w'), indent=1)
