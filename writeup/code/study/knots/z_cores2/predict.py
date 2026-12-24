# Derived (local Hardy-Littlewood) core pair terms for a cell, computed WITHOUT any Legendre symbol: only the
# squarefree moduli of the band, PNT counts of shifts and the local factors. argv: x1 x2 tag
import numpy as np, math, sys, json
from sympy import primerange, factorint
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
xc = (x1 * x2) ** 0.5; kmax = int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(int(0.9 * xc), kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
cores = [c for c in range(1, 31) if all(e == 1 for e in factorint(c).values())]
QS = list(primerange(3, 3000))
def leg(a, q):
    a %= q
    return 0 if a == 0 else (1 if pow(a, (q - 1) // 2, q) == 1 else -1)
def Eq_product(c, s, cp, sp, cls):
    tot = 1.0
    for q in QS:
        p1 = q / (q + 1.0); sig = 1 if cls == 1 else leg(-1, q)
        dc, dcp = c % q == 0, cp % q == 0
        if not dc and not dcp: tot *= 1 + p1 * leg(s * sp * c * cp, q) / (q - 1.0) ** 2
        elif dc and dcp: tot *= p1 * (q / (q - 1.0)) ** 2
        elif dc: tot *= -sig * p1 * q * leg(-sp * cp, q) / (q - 1.0) ** 2
        else: tot *= -sig * p1 * q * leg(-s * c, q) / (q - 1.0) ** 2
    return tot
out = {"P": P, "K": {}}
for cls in (1, 3):
    k = ks[ks % 4 == cls].astype(np.float64); out["K"][cls] = int(len(k))
    clist = cores if cls == 1 else [c for c in cores if c % 2 == 0]
    mm = np.arange(2 if cls == 1 else 1, int(math.sqrt(x2 - x1)) + 2, 2); Ncs = {}
    for c in clist:
        for s in (1, -1):
            v = np.zeros(len(k))
            for a in mm:
                y = k + s * c * a * a; ok = (y >= x1) & (y < x2)
                if ok.any(): v[ok] += 2 / np.log(y[ok])
            Ncs[(c, s)] = v
    def pair(c, cp):
        if cls == 1 and ((c % 2) != (cp % 2)): return 0.0
        tot = 0.0
        for s in (1, -1):
            for sp in (1, -1):
                sgn = 1 if cls == 1 else s * sp
                tot += sgn * (Ncs[(c, s)] * Ncs[(cp, sp)]).mean() * Eq_product(c, s, cp, sp, cls)
        return tot / P
    own = {c: pair(c, c) for c in clist}
    cross = {f"{c},{cp}": 2 * pair(c, cp) for i, c in enumerate(clist) for cp in clist[i + 1:]}
    out[cls] = {"own": own, "cross": cross, "cum_own_30": sum(own.values()), "cum_cross_30": sum(cross.values())}
    print(f"class {cls}: own", {c: round(v, 4) for c, v in own.items()})
    big = sorted(cross.items(), key=lambda t: -abs(t[1]))[:12]
    print(f"class {cls}: largest |cross|", [(a, round(b, 4)) for a, b in big])
    print(f"class {cls}: sum own c<=30 {out[cls]['cum_own_30']:.4f}, sum cross {out[cls]['cum_cross_30']:.4f}")
json.dump(out, open(f"predict_{tag}.json", "w"), indent=1, default=float)
