"""V(Y) for consecutive Y = X..X+200: strict (b > Y/a) and non-strict (b >= Y/a) lower hulls over the band.
Usage: verts_seq.py X [count]  -> JSON lines + summary."""
import sys, json
from math import isqrt, log
import numpy as np

def lower_hull_count(a, b):
    # monotone chain on points sorted by a (strictly increasing a); returns number of vertices
    H = []
    for x, y in zip(a.tolist(), b.tolist()):
        while len(H) >= 2:
            (x0, y0), (x1, y1) = H[-2], H[-1]
            if (x1 - x0) * (y - y0) - (y1 - y0) * (x - x0) <= 0: H.pop()
            else: break
        H.append((x, y))
    return len(H)

def ndiv(n):
    c = 0; d = 1
    while d * d <= n:
        if n % d == 0: c += 1 if d * d == n else 2
        d += 1
    return c

def run(X, count=201):
    rows = []
    for Y in range(X, X + count):
        A = isqrt(Y); z = int(round(Y ** 0.41))
        aa = np.arange(z + 1, A + 1, dtype=np.int64)
        bs = Y // aa + 1
        bn = (Y + aa - 1) // aa
        Vs = lower_hull_count(aa, bs); Vn = lower_hull_count(aa, bn)
        pred = 0.692 * Y ** (1 / 3) * log(A / z)
        dband = int(np.sum(Y % aa == 0))
        rows.append(dict(Y=Y, Vs=Vs, Vn=Vn, pred=round(pred, 2), d=ndiv(Y), dband=dband))
    Vs = np.array([r['Vs'] for r in rows], float); Vn = np.array([r['Vn'] for r in rows], float)
    pred = np.array([r['pred'] for r in rows]); d = np.array([r['d'] for r in rows], float)
    db = np.array([r['dband'] for r in rows], float)
    ratio = Vs / pred
    def corr(u, v):
        if u.std() == 0 or v.std() == 0: return 0.0
        return float(np.corrcoef(u, v)[0, 1])
    diff = Vn - Vs
    summ = dict(X=X, count=count, mean_ratio_strict=round(float(ratio.mean()), 4), sd_ratio=round(float(ratio.std()), 4),
                cprime_strict=round(float(ratio.mean() * 0.692), 4),
                mean_ratio_nonstrict=round(float((Vn / pred).mean()), 4),
                corr_ratio_d=round(corr(ratio, d), 4), corr_ratio_dband=round(corr(ratio, db), 4),
                corr_diff_dband=round(corr(diff, db), 4), mean_diff=round(float(diff.mean()), 3),
                mean_dband=round(float(db.mean()), 3),
                diff_per_oncurve=round(float(diff[db > 0].sum() / db[db > 0].sum()), 3) if db.sum() > 0 else None,
                ratio_by_d=[ (int(k), round(float(ratio[d == k].mean()), 4), int((d == k).sum())) for k in sorted(set(d.tolist())) if (d == k).sum() >= 5])
    return rows, summ

if __name__ == "__main__":
    X = int(float(sys.argv[1])); count = int(sys.argv[2]) if len(sys.argv) > 2 else 201
    rows, summ = run(X, count)
    with open(f"seq_{X}.json", "w") as f: json.dump(dict(rows=rows, summary=summ), f)
    print(json.dumps(summ))
