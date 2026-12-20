import sys, cmath
from math import comb, sqrt
from collections import defaultdict
from hist import load
from validate_counts import formula

def squares_w(n):
    c = defaultdict(int)
    if n % 2 or n < 2: return c
    h = n // 2
    for k in range(0, h):
        w = k + 2 if h >= 1 else 1
        if w % 2: c[w] += comb(h - 1, k)
    return c

def base_w(Hn, n):
    c = defaultdict(int)
    for (w, b), v in Hn["S"].items(): c[w] += v
    for w, v in squares_w(n).items(): c[w] -= v
    return c

def base_b(Hn, n):
    c = defaultdict(int)
    for (w, b), v in Hn["S"].items(): c[b] += v
    if n % 2 == 0: c[0] -= sum(squares_w(n).values())
    return c

def irr_w(Hn):
    c = defaultdict(int)
    for (w, b), v in Hn["I"].items(): c[w] += v
    return c

def irr_b(Hn):
    c = defaultdict(int)
    for (w, b), v in Hn["I"].items(): c[b] += v
    return c

def check_totals(H, n, with_mu):
    N = sum(H[n]["I"].values())
    assert N == formula(n), (n, N)
    assert sum(H[n]["S"].values()) == 2 ** (n - 2), n
    if with_mu:
        assert sum(H[n]["M"].values()) == 0, n

def fourier_z2(ci, cb, n, m):
    N = sum(ci.values()); T = sum(cb.values()); fpc = 1 - N / T
    e = lambda w: cmath.exp(2j * cmath.pi * w / m)
    Eb = sum(v * e(w) for w, v in cb.items()) / T
    var = 1 - abs(Eb) ** 2
    dev = sum(v * e(w) for w, v in ci.items()) - N * Eb
    return abs(dev) ** 2 / (N * fpc * var), dev

def rigidity(ci, cb, n):
    N = sum(ci.values()); T = sum(cb.values()); fpc = 1 - N / T
    x = d = 0
    for w in cb:
        if w < 9 or w > n - 6: continue
        e = N * cb[w] / T
        if e < 20: continue
        x += (ci[w] - e) ** 2 / (e * fpc); d += 1
    return x, d

def b11_chi(ci, cb, n):
    N = sum(ci.values()); T = sum(cb.values()); fpc = 1 - N / T
    x = d = 0
    for b in cb:
        e = N * cb[b] / T
        if e < 20: continue
        x += (ci[b] - e) ** 2 / (e * fpc); d += 1
    return x, d

def rs_irr(ci, cb):
    N = sum(ci.values()); T = sum(cb.values()); fpc = 1 - N / T
    Eb = sum(v * (-1) ** b for b, v in cb.items()) / T
    dev = sum(v * (-1) ** b for b, v in ci.items()) - N * Eb
    return dev / sqrt(N * fpc * (1 - Eb ** 2))

def mu_stats(Hn, n):
    M = Hn["M"]
    rs = sum(v * (-1) ** b for (w, b), v in M.items()) / 2 ** (n / 2)
    ws = {}
    for m in range(3, 13):
        ws[m] = abs(sum(v * cmath.exp(2j * cmath.pi * w / m) for (w, b), v in M.items())) / 2 ** (n / 2)
    return rs, ws

def report(fn, nlo, nhi, mu_hi):
    H = load(fn)
    out = {}
    z2 = defaultdict(list); rig = []; bch = []; rsz = []; murs = {}; muw = {}
    for n in range(nlo, nhi + 1):
        check_totals(H, n, n <= mu_hi)
        ci, cb = irr_w(H[n]), base_w(H[n], n)
        for m in range(3, 13):
            z2[m].append(fourier_z2(ci, cb, n, m)[0])
        rig.append(rigidity(ci, cb, n))
        bi, bb = irr_b(H[n]), base_b(H[n], n)
        bch.append(b11_chi(bi, bb, n))
        rsz.append(rs_irr(bi, bb))
        if n <= mu_hi:
            murs[n], muw[n] = mu_stats(H[n], n)
    print("range n = %d..%d" % (nlo, nhi))
    print("G1 mean z^2 per m:", {m: round(sum(v) / len(v), 3) for m, v in z2.items()})
    allz = [x for v in z2.values() for x in v]
    print("G1 overall mean z^2 %.3f, max z^2 %.2f, count %d" % (sum(allz) / len(allz), max(allz), len(allz)))
    print("R1 rigidity per n:", [round(x / d, 3) for x, d in rig], "pooled %.3f dof %d" % (sum(x for x, d in rig) / sum(d for x, d in rig), sum(d for x, d in rig)))
    print("B1 b11 chi2/dof per n:", [round(x / d, 3) for x, d in bch], "pooled %.3f dof %d" % (sum(x for x, d in bch) / sum(d for x, d in bch), sum(d for x, d in bch)))
    print("RS1 irr z per n:", [round(z, 3) for z in rsz], "max |z| %.3f mean z^2 %.3f" % (max(abs(z) for z in rsz), sum(z * z for z in rsz) / len(rsz)))
    if murs:
        print("MU1 mu*RS / 2^(n/2):", {n: round(v, 3) for n, v in murs.items()}, "max %.3f" % max(abs(v) for v in murs.values()))
        print("MU2 max_m |mu e(w/m)| / 2^(n/2):", {n: round(max(v.values()), 3) for n, v in muw.items()})
        print("MU2 mean square over (n,m): %.3f" % (sum(x * x for v in muw.values() for x in v.values()) / sum(len(v) for v in muw.values())))
if __name__ == "__main__" and len(sys.argv) == 5:
    report(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))

def positions(Hn):
    p = {}
    for line_key, v in Hn["POSRAW"].items():
        p[line_key] = v
    return p

def load_pos(fn):
    P = defaultdict(dict)
    for line in open(fn):
        q = line.split()
        if len(q) == 4 and q[1] == "POS":
            P[int(q[0])][int(q[2])] = int(q[3])
    return P

def pos_z(n, cnt):
    N = formula(n)
    T = 2 ** (n - 2) - (2 ** (n // 2 - 2) if n % 2 == 0 else 0)
    out = []
    for i in range(1, n // 2 + 1):
        e = N * 2 ** (n - 3) / T if (n % 2 == 0 and i % 2 == 1) else N / 2
        out.append((i, (cnt[i] - e) / sqrt(N / 4)))
    return out

def odd_residual(n, cnt):
    N = formula(n)
    T = 2 ** (n - 2) - 2 ** (n // 2 - 2)
    e = N * 2 ** (n - 3) / T
    return sum(cnt[i] - e for i in range(1, n, 2)) / (2 ** (n / 2) / n)

def low_weight_z(Hn, n, w):
    ci, cb = irr_w(Hn), base_w(Hn, n)
    N = sum(ci.values()); T = sum(cb.values())
    e = N * cb[w] / T
    return (ci[w] - e) / sqrt(e * (1 - N / T))

def report2(fn, nlo, nhi, mu_hi):
    H = load(fn); P = load_pos(fn)
    tz = tp = 0; inner = []; outer = []
    for n in range(nlo, nhi + 1):
        assert sum(P[n][i] for i in P[n]) == sum(w * v for (w, b), v in H[n]["I"].items()), n
        for i, z in pos_z(n, P[n]):
            tz += z * z; tp += i / n
            (inner if i > n / 4 else outer).append(z * z)
    print("L3 position RMT ratio %.3f ; inner/outer mean z^2 %.3f / %.3f = %.2f" % (tz / tp, sum(inner) / len(inner), sum(outer) / len(outer), (sum(inner) / len(inner)) / (sum(outer) / len(outer))))
    x2 = d2 = 0
    for n in range(nlo, min(nhi, mu_hi) + 1):
        ci = defaultdict(int)
        for (w, b), v in H[n]["P2"].items(): ci[w] += v
        x, d = rigidity(ci, base_w(H[n], n), n); x2 += x; d2 += d
    if d2: print("P2 comparator pooled %.3f dof %d" % (x2 / d2, d2))

if __name__ == "__main__" and len(sys.argv) > 5:
    report2(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
