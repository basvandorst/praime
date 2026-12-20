import sys, math
from wincmp import WT, load

def evaluate(f):
    n, cnt, D = load(f)
    rho = cnt / 2 ** n
    dn = 2 ** (-n / 4)
    out = []
    g1 = []
    for (k, s, r), (c, s1, s2) in sorted(D.items()):
        if (k, s, r) not in WT or r > 6 or c < 64:
            continue
        H = 2 ** k
        mu = H * rho
        v = s2 / c - 2 * mu * s1 / c + mu * mu
        p = H * rho * (1 - rho) + H * rho * rho * WT[(k, s, r)]
        se = math.sqrt((2 + 1 / mu) / c)
        tol = 3 * se + dn
        g1.append((k, s, r, int(c), v / p, tol, abs(v / p - 1) <= tol))
    out.append(('G1 carry-depth variance', g1, sum(1 for x in g1 if not x[6]) <= max(1, math.ceil(0.05 * len(g1)))))
    g2 = []
    g3 = []
    for k in (8, 10, 12):
        H = 2 ** k
        mu = H * rho
        for s in (H // 2, H // 4, 3 * H // 4):
            def grp(rs):
                c = sum(D[(k, s, r)][0] for r in rs)
                s1 = sum(D[(k, s, r)][1] for r in rs)
                s2 = sum(D[(k, s, r)][2] for r in rs)
                v = s2 / c - 2 * mu * s1 / c + mu * mu
                p = sum(D[(k, s, r)][0] * (H * rho * (1 - rho) + H * rho * rho * WT[(k, s, r)]) for r in rs) / c
                return v, p, math.sqrt((2 + 1 / mu) / c)
            v0, p0, se0 = grp([0])
            vd, pd, sed = grp([2, 3, 4, 5, 6])
            q, qp = v0 / vd, p0 / pd
            tol = 3 * math.sqrt(se0 ** 2 + sed ** 2) + dn
            g2.append((k, s, q, qp, tol, abs(q - qp) <= tol))
            if k in (8, 10):
                g3.append((k, s, v0 < vd))
    out.append(('G2 shallow/deep ratio', g2, all(x[5] for x in g2)))
    out.append(('G3 shallow below deep', g3, sum(1 for x in g3 if not x[2]) <= 1))
    return out

if __name__ == '__main__':
    for name, rows, ok in evaluate(sys.argv[1]):
        print('%-28s %s' % (name, 'PASS' if ok else 'FAIL'))
        for r in rows:
            print('    ', ' '.join(('%.5g' % x) if isinstance(x, float) else str(x) for x in r))
