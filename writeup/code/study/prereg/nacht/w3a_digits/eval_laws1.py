import sys
from laws import *

def run(test_fn, n32_fn, lo=25, hi=30, mu_hi=28, odd_ns=(26, 28, 30), big=32):
    H = load(test_fn); P = load_pos(test_fn)
    res = []
    z2 = []; rig = []; bch = []; rsz = []; murs = []; muw = []
    for n in range(lo, hi + 1):
        check_totals(H, n, n <= mu_hi)
        assert sum(P[n].values()) == sum(w * v for (w, b), v in H[n]["I"].items()), n
        ci, cb = irr_w(H[n]), base_w(H[n], n)
        for m in range(3, 13): z2.append(fourier_z2(ci, cb, n, m)[0])
        rig.append(rigidity(ci, cb, n))
        bi, bb = irr_b(H[n]), base_b(H[n], n)
        bch.append(b11_chi(bi, bb, n)); rsz.append(rs_irr(bi, bb))
        if n <= mu_hi:
            r, ws = mu_stats(H[n], n); murs.append(r); muw.extend(ws.values())
    g1 = sum(z2) / len(z2)
    res.append(("G1 mean z^2 <= 1.3 and max z^2 <= 12", g1 <= 1.3 and max(z2) <= 12, "mean %.3f max %.2f" % (g1, max(z2))))
    r1 = sum(x for x, d in rig) / sum(d for x, d in rig)
    res.append(("R1 pooled mid-weight chi2/dof <= 0.85", r1 <= 0.85, "%.3f (dof %d), per n %s" % (r1, sum(d for x, d in rig), [round(x / d, 3) for x, d in rig])))
    x2 = d2 = 0
    for n in range(lo, mu_hi + 1):
        c2 = defaultdict(int)
        for (w, b), v in H[n]["P2"].items(): c2[w] += v
        x, d = rigidity(c2, base_w(H[n], n), n); x2 += x; d2 += d
    res.append(("R1c P2 comparator pooled >= 1.3", x2 / d2 >= 1.3, "%.3f (dof %d)" % (x2 / d2, d2)))
    tz = tp = 0; inner = []; outer = []
    for n in range(lo, hi + 1):
        for i, z in pos_z(n, P[n]):
            tz += z * z; tp += i / n
            (inner if i > n / 4 else outer).append(z * z)
    ratio = tz / tp; io = (sum(inner) / len(inner)) / (sum(outer) / len(outer))
    res.append(("L3 RMT ratio in [0.5, 1.6]", 0.5 <= ratio <= 1.6, "%.3f" % ratio))
    res.append(("L3b inner/outer >= 2.0", io >= 2.0, "%.2f (inner %.3f outer %.3f)" % (io, sum(inner) / len(inner), sum(outer) / len(outer))))
    b1 = sum(x for x, d in bch) / sum(d for x, d in bch)
    res.append(("B1 b11 pooled chi2/dof in [1.2, 3.5]", 1.2 <= b1 <= 3.5, "%.3f (dof %d) per n %s" % (b1, sum(d for x, d in bch), [round(x / d, 2) for x, d in bch])))
    res.append(("RS1 max |z| <= 4.5", max(abs(z) for z in rsz) <= 4.5, str([round(z, 3) for z in rsz])))
    res.append(("MU1 |mu RS|/2^(n/2) <= 5", max(abs(r) for r in murs) <= 5, str([round(r, 3) for r in murs])))
    res.append(("MU2 max |mu e(w/m)|/2^(n/2) <= 4", max(muw) <= 4, "max %.3f mean square %.3f" % (max(muw), sum(x * x for x in muw) / len(muw))))
    o = {n: odd_residual(n, P[n]) for n in odd_ns}
    res.append(("E8b |odd residual|/s <= 8 at n=26,28,30", all(abs(v) <= 8 for v in o.values()), str({n: round(v, 2) for n, v in o.items()})))
    if n32_fn:
        H32 = load(n32_fn); P32 = load_pos(n32_fn)
        check_totals(H32, big, False)
        v = odd_residual(big, P32[big])
        res.append(("E8a odd residual/s > 16.31 at n=32", v > 16.31, "%.2f" % v))
    for name, ok, val in res:
        print("%-45s %s  %s" % (name, "PASS" if ok else "FAIL", val))

if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
