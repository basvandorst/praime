import math
import sys


def load(path):
    rows = []
    with open(path) as f:
        head = f.readline().split()
        for line in f:
            p = line.split()
            if len(p) != len(head):
                continue
            d = dict(zip(head, p))
            rows.append({
                "n": int(d["n"]), "h": int(d["h"]), "k": int(d["k"]),
                "degh": int(d["degh"]), "degk": int(d["degk"]),
                "degsum": int(d["degsum"]), "N4": int(d["N4"]),
                "S4": float(d["S4"]), "pred": float(d["pred"]),
                "Z4": float(d["Z4"]), "c2": int(d["c2"]), "cfdeg": int(d["cfdeg"]),
            })
    return rows


def stats(v):
    m = sum(v) / len(v)
    rms = math.sqrt(sum(x * x for x in v) / len(v))
    return m, rms, min(v), max(v)


def corr(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def histogram(v, lo, hi, nb):
    w = (hi - lo) / nb
    counts = [0] * nb
    under = over = 0
    for x in v:
        if x < lo:
            under += 1
        elif x >= hi:
            over += 1
        else:
            counts[int((x - lo) / w)] += 1
    lines = []
    if under:
        lines.append("  < %-7.1f %5d" % (lo, under))
    for i, c in enumerate(counts):
        a, b = lo + i * w, lo + (i + 1) * w
        lines.append("  %+7.1f..%+7.1f %5d %s" % (a, b, c, "#" * min(70, c)))
    if over:
        lines.append("  >=%-7.1f %5d" % (hi, over))
    return lines


def report_set(name, rows):
    z = [r["Z4"] for r in rows]
    az = [abs(x) for x in z]
    m, rms, lo, hi = stats(z)
    print("== %s : %d pairs ==" % (name, len(rows)))
    print("  mean Z4      %+.4f" % m)
    print("  rms |Z4|     %.4f" % rms)
    print("  max |Z4|     %.4f   (at h=%d k=%d)" % (max(az), rows[az.index(max(az))]["h"], rows[az.index(max(az))]["k"]))
    print("  median |Z4|  %.4f" % sorted(az)[len(az) // 2])
    print("  min/max Z4   %+.4f / %+.4f" % (lo, hi))
    print("  registered pass rule max|Z4|<=40 and rms|Z4|<=12 : %s" %
          ("PASS" if max(az) <= 40 and rms <= 12 else "FAIL"))
    print("  histogram of Z4:")
    for l in histogram(z, -40, 40, 16):
        print(l)
    print()
    return rows


def correlations(name, rows):
    print("== correlations, %s ==" % name)
    e = [r["N4"] - r["pred"] for r in rows]
    z = [r["Z4"] for r in rows]
    az = [abs(x) for x in z]
    s4 = [r["S4"] for r in rows]
    dh = [float(r["degh"]) for r in rows]
    dmax = [float(max(r["degh"], r["degk"])) for r in rows]
    print("  corr(Z4, S4)          %+.4f" % corr(z, s4))
    print("  corr(|Z4|, S4)        %+.4f" % corr(az, s4))
    print("  corr(|Z4|, sqrt S4)   %+.4f" % corr(az, [math.sqrt(x) for x in s4]))
    print("  corr(Z4, deg h)       %+.4f" % corr(z, dh))
    print("  corr(|Z4|, deg h)     %+.4f" % corr(az, dh))
    print("  corr(|Z4|, max deg)   %+.4f" % corr(az, dmax))
    print("  corr(|Z4|, N4)        %+.4f" % corr(az, [float(r["N4"]) for r in rows]))
    print("  Z4^2 / S4 mean        %.4f" % (sum(x * x / s for x, s in zip(z, s4)) / len(z)))
    for c2 in (1, 3):
        sub = [r for r in rows if r["c2"] == c2]
        if not sub:
            continue
        zz = [r["Z4"] for r in sub]
        print("  c2=%d (t^2+t+1 divides %s): %d pairs, mean Z4 %+.4f, rms|Z4| %.4f, max|Z4| %.4f, mean S4 %.3f" %
              (c2, "exactly one of h,k,h+k" if c2 == 1 else "all three",
               len(sub), sum(zz) / len(zz), math.sqrt(sum(x * x for x in zz) / len(zz)),
               max(abs(x) for x in zz), sum(r["S4"] for r in sub) / len(sub)))
    for lab, sel in (("cfdeg==2 (gcd = t(t+1) only)", lambda r: r["cfdeg"] == 2),
                     ("cfdeg 3-4", lambda r: 3 <= r["cfdeg"] <= 4),
                     ("cfdeg>=5 (common factor of deg>=3)", lambda r: r["cfdeg"] >= 5)):
        sub = [r for r in rows if sel(r)]
        if not sub:
            continue
        zz = [r["Z4"] for r in sub]
        print("  %-36s %4d pairs, mean Z4 %+.4f, rms|Z4| %.4f, mean S4 %.3f" %
              (lab, len(sub), sum(zz) / len(zz), math.sqrt(sum(x * x for x in zz) / len(zz)),
               sum(r["S4"] for r in sub) / len(sub)))
    bands = [(0, 7), (8, 11), (12, 15), (16, 19), (20, 24)]
    for a, b in bands:
        sub = [r for r in rows if a <= max(r["degh"], r["degk"]) <= b]
        if not sub:
            continue
        zz = [r["Z4"] for r in sub]
        print("  max(deg h,deg k) in %2d..%2d: %4d pairs, mean Z4 %+.4f, rms|Z4| %.4f" %
              (a, b, len(sub), sum(zz) / len(zz), math.sqrt(sum(x * x for x in zz) / len(zz))))
    print()


def fit_exponent(paths):
    print("== scaling fit on the fixed 48-pair set ==")
    ns, lr, lm, lmed = [], [], [], []
    print("   n   pairs    rms|N4-pred|   mean|N4-pred|   median|N4-pred|   rms|Z4|   mean N4")
    for p in paths:
        rows = load(p)
        n = rows[0]["n"]
        e = [abs(r["N4"] - r["pred"]) for r in rows]
        rms = math.sqrt(sum(x * x for x in e) / len(e))
        mean = sum(e) / len(e)
        med = sorted(e)[len(e) // 2]
        rz = math.sqrt(sum(r["Z4"] ** 2 for r in rows) / len(rows))
        print("  %2d   %4d    %12.4f   %13.4f   %15.4f   %9.4f   %8.1f" %
              (n, len(rows), rms, mean, med, rz, sum(r["N4"] for r in rows) / len(rows)))
        ns.append(float(n))
        lr.append(math.log(rms))
        lm.append(math.log(mean))
        lmed.append(math.log(med))

    def lin(x, y):
        n = len(x)
        mx, my = sum(x) / n, sum(y) / n
        b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sum((a - mx) ** 2 for a in x)
        a0 = my - b * mx
        res = [c - (a0 + b * a) for a, c in zip(x, y)]
        ss = math.sqrt(sum(r * r for r in res) / max(1, n - 2))
        se = ss / math.sqrt(sum((a - mx) ** 2 for a in x))
        return b, a0, se

    for lab, y in (("rms", lr), ("mean", lm), ("median", lmed)):
        b, a0, se = lin(ns, y)
        print("  one-parameter fit  log %s|N4-pred| = c + alpha*n*log2 :" % lab)
        print("     alpha = %.4f  (+- %.4f)   i.e. error ~ 2^(%.4f n)" % (b / math.log(2), se / math.log(2), b / math.log(2)))

    def lin2(x, y):
        import itertools
        A = [[1.0, a, math.log(a)] for a in x]
        AtA = [[sum(r[i] * r[j] for r in A) for j in range(3)] for i in range(3)]
        Aty = [sum(A[t][i] * y[t] for t in range(len(y))) for i in range(3)]
        M = [AtA[i] + [Aty[i]] for i in range(3)]
        for i in range(3):
            p = max(range(i, 3), key=lambda r: abs(M[r][i]))
            M[i], M[p] = M[p], M[i]
            for r in range(3):
                if r == i:
                    continue
                f = M[r][i] / M[i][i]
                for c in range(4):
                    M[r][c] -= f * M[i][c]
        return [M[i][3] / M[i][i] for i in range(3)]

    c0, b1, b2 = lin2(ns, lr)
    print("  two-parameter fit  log rms|N4-pred| = c + alpha*n*log2 + beta*log n :")
    print("     alpha = %.4f, beta = %+.4f   i.e. error ~ 2^(%.4f n) * n^(%+.4f)" %
          (b1 / math.log(2), b2, b1 / math.log(2), b2))
    print("  registered guess: error ~ 2^(n/2) / n^2, i.e. alpha = 0.5, beta = -2")
    print()


if __name__ == "__main__":
    base = "/home/bas/tien-experimenten/ronde4/"
    for n in (22, 24):
        rows = load(base + "q4p_main%d.txt" % n)
        report_set("n = %d, main set" % n, rows)
    for n in (22, 24):
        correlations("n = %d, main set" % n, load(base + "q4p_main%d.txt" % n))
    fit_exponent([base + "q4p_fit%d.txt" % n for n in (16, 18, 20, 22, 24)])
    allrows = load(base + "q4p_main22.txt") + load(base + "q4p_main24.txt")
    correlations("n = 22 and 24 pooled", allrows)


def extra():
    base = "/home/bas/tien-experimenten/ronde4/"
    print("== prediction bias check (is the singular series itself right?) ==")
    print("   set        pairs   sum N4 / sum pred   mean(N4/pred)   mean Z4   s.e.(mean Z4)")
    for lab, p in [("fit %d" % n, base + "q4p_fit%d.txt" % n) for n in (16, 18, 20, 22, 24)] + \
                  [("main 22", base + "q4p_main22.txt"), ("main 24", base + "q4p_main24.txt")]:
        rows = load(p)
        sn = sum(r["N4"] for r in rows)
        sp = sum(r["pred"] for r in rows)
        rat = sum(r["N4"] / r["pred"] for r in rows) / len(rows)
        z = [r["Z4"] for r in rows]
        mz = sum(z) / len(z)
        sd = math.sqrt(sum(x * x for x in z) / len(z))
        print("  %-10s %5d   %17.6f   %13.6f   %+7.3f   %7.3f" %
              (lab, len(rows), sn / sp, rat, mz, sd / math.sqrt(len(rows))))
    print()

    print("== Poisson-normalised error W = (N4 - pred)/sqrt(pred) ==")
    print("   set        pairs   mean W    rms W    max|W|   corr(|W|,S4)  corr(|W|,degh)")
    for lab, p in [("fit %d" % n, base + "q4p_fit%d.txt" % n) for n in (16, 18, 20, 22, 24)] + \
                  [("main 22", base + "q4p_main22.txt"), ("main 24", base + "q4p_main24.txt")]:
        rows = load(p)
        w = [(r["N4"] - r["pred"]) / math.sqrt(r["pred"]) for r in rows]
        aw = [abs(x) for x in w]
        print("  %-10s %5d  %+7.4f  %7.4f  %7.4f   %+10.4f   %+12.4f" %
              (lab, len(rows), sum(w) / len(w), math.sqrt(sum(x * x for x in w) / len(w)),
               max(aw), corr(aw, [r["S4"] for r in rows]),
               corr(aw, [float(r["degh"]) for r in rows])))
    print()

    print("== scaling fit with the registered n-power fixed (beta = -2) ==")
    ns, ly = [], []
    for n in (16, 18, 20, 22, 24):
        rows = load(base + "q4p_fit%d.txt" % n)
        rms = math.sqrt(sum((r["N4"] - r["pred"]) ** 2 for r in rows) / len(rows))
        ns.append(float(n))
        ly.append(math.log(rms * n * n))
    nn = len(ns)
    mx, my = sum(ns) / nn, sum(ly) / nn
    b = sum((a - mx) * (c - my) for a, c in zip(ns, ly)) / sum((a - mx) ** 2 for a in ns)
    res = [c - (my + b * (a - mx)) for a, c in zip(ns, ly)]
    se = math.sqrt(sum(r * r for r in res) / (nn - 2)) / math.sqrt(sum((a - mx) ** 2 for a in ns))
    print("  alpha = %.4f (+- %.4f) with n^-2 divided out; registered value 0.5" %
          (b / math.log(2), se / math.log(2)))
    eff = 0.5 - 2.0 * (math.log(24) - math.log(16)) / (8.0 * math.log(2))
    print("  a pure 2^(alpha n) fit to data that really behaves as 2^(n/2)/n^2 over n=16..24")
    print("  would report alpha = %.4f, not 0.5" % eff)
    print()


extra()


def wbreak():
    base = "/home/bas/tien-experimenten/ronde4/"
    rows = load(base + "q4p_main22.txt") + load(base + "q4p_main24.txt")
    for r in rows:
        r["W"] = (r["N4"] - r["pred"]) / math.sqrt(r["pred"])
    print("== breakdown of W (scale-free error), n=22 and 24 pooled ==")

    def line(lab, sub):
        if not sub:
            return
        w = [r["W"] for r in sub]
        m = sum(w) / len(w)
        rms = math.sqrt(sum(x * x for x in w) / len(w))
        print("  %-42s %4d   mean W %+.4f (s.e. %.4f)   rms W %.4f   max|W| %.4f" %
              (lab, len(sub), m, rms / math.sqrt(len(sub)), rms, max(abs(x) for x in w)))

    line("all", rows)
    line("t^2+t+1 divides exactly one of h,k,h+k", [r for r in rows if r["c2"] == 1])
    line("t^2+t+1 divides all three", [r for r in rows if r["c2"] == 3])
    line("gcd(h,k) = t(t+1) exactly", [r for r in rows if r["cfdeg"] == 2])
    line("gcd(h,k) deg 3-4 (no deg>=3 prime)", [r for r in rows if 3 <= r["cfdeg"] <= 4])
    line("gcd(h,k) has a prime factor of deg>=3", [r for r in rows if r["cfdeg"] >= 5])
    for a, b in ((0, 7), (8, 11), (12, 15), (16, 19), (20, 24)):
        line("max(deg h,deg k) in %2d..%2d" % (a, b),
             [r for r in rows if a <= max(r["degh"], r["degk"]) <= b])
    print("  corr(W, S4)      %+.4f" % corr([r["W"] for r in rows], [r["S4"] for r in rows]))
    print("  corr(|W|, S4)    %+.4f" % corr([abs(r["W"]) for r in rows], [r["S4"] for r in rows]))
    print("  corr(|W|, deg h) %+.4f" % corr([abs(r["W"]) for r in rows], [float(r["degh"]) for r in rows]))
    print("  corr(|W|, c2)    %+.4f" % corr([abs(r["W"]) for r in rows], [float(r["c2"]) for r in rows]))
    print("  corr(|W|, cfdeg) %+.4f" % corr([abs(r["W"]) for r in rows], [float(r["cfdeg"]) for r in rows]))
    print("  histogram of W:")
    for l in histogram([r["W"] for r in rows], -6, 6, 24):
        print(l)
    print()


wbreak()
