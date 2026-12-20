import math, sys, collections

def load(fn):
    d = collections.defaultdict(dict)
    for line in open(fn):
        if line.startswith("#"):
            continue
        f = line.split()
        h, x, v = int(f[0]), float(f[1]), int(f[2])
        if v == 1 and h > x / 2:
            continue
        d[(x, v)][h] = dict(S=float(f[3]), M=float(f[5]), r=float(f[6]), core=float(f[7]), three=float(f[8]))
    return d

def lam(rows):
    sM = sum(r["M"] for r in rows.values())
    sO = sum(r["r"] * r["M"] for r in rows.values())
    lamv = 1 + sO / sM
    n = len(rows)
    R = sO / sM
    res = [(r["r"] - R) * r["M"] for r in rows.values()]
    mM = sM / n
    se = math.sqrt(sum(e * e for e in res) / (n - 1) / n) / mM
    return lamv, se, n

for fn in sys.argv[1:]:
    d = load(fn)
    for (x, v), rows in sorted(d.items()):
        l, se, n = lam(rows)
        rs = sorted(r["r"] for r in rows.values())
        print("%s x=%.0e var=%d n=%d lambda_HL=%.4f samplingSE=%.4f  per-h ratio min/med/max %.3f %.3f %.3f  L=%.3f  L*(0.5-lam)=%.3f" % (
            fn, x, v, n, l, se, rs[0], rs[len(rs) // 2], rs[-1], math.log(x), math.log(x) * (0.5 - l)))
