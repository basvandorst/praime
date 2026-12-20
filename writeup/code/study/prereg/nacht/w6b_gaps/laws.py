import sys, math, json
from gapcmp import parse, chi, tail, corr, corr2
from varpred import V_al, V_sl, load

HS = [16, 24, 32, 64, 100, 128, 256, 300, 512, 1000, 1024, 4096]
SHAPE_HS = [16, 24, 32, 64, 100, 128]
CARRY_KS = [4, 5, 6, 7, 8, 9, 10, 12]
EDGES = list(range(2, 60, 2)) + list(range(60, 200, 10)) + [200, 260, 350, 100000]


def wmodel(f):
    W = {}
    for l in open(f):
        a = l.split()
        if a and a[0] == 'wmodel':
            W[int(a[1])] = (float(a[3]), float(a[5]), float(a[7]))
    return W


def shape(var, m3, m4):
    return m3 / var ** 1.5, m4 / var ** 2 - 3


def pois_se(lam, neff):
    s2 = lam
    m3 = lam
    m4 = lam + 3 * lam ** 2
    m6 = lam + 25 * lam ** 2 + 15 * lam ** 3
    m8 = lam + 119 * lam ** 2 + 490 * lam ** 3 + 105 * lam ** 4
    return math.sqrt((m6 - m3 ** 2) / neff) / s2 ** 1.5, math.sqrt((m8 - m4 ** 2) / neff) / s2 ** 2


def evaluate(n, cnt, datafile, mprim, malt, mcram):
    out = []
    rho = cnt / 2 ** n
    dn = 2 ** (-n / 4)
    D = load(datafile)
    assert D['cnt'] == cnt
    al = []
    for k in range(3, n - 9):
        H = 2 ** k
        nb, m, v = D['al'][k]
        p = V_al(n, cnt, k)
        tol = 3 * math.sqrt((2 + 1 / (H * rho)) / nb) + dn
        al.append((k, v / p, tol, abs(v / p - 1) <= tol, v / (H * rho)))
    out.append(('A1 aligned var', al, sum(1 for x in al if not x[3]) <= max(1, math.ceil(0.05 * len(al)))))
    sl = []
    for H in HS:
        nw, m, v, m3, m4 = D['sl'][H]
        p = V_sl(n, cnt, H)
        tol = 3 * math.sqrt((2 + 1 / (H * rho)) * 2 * H / 2 ** n) + dn
        sl.append((H, v / p, tol, abs(v / p - 1) <= tol, v / (H * rho)))
    out.append(('A2 sliding var', sl, sum(1 for x in sl if not x[3]) <= max(1, math.ceil(0.05 * len(sl)))))
    pois = [x for x in al if x[0] >= 5] + [x for x in sl if x[0] >= 64]
    out.append(('A2p Poisson rejected', [(x[0], x[4], abs(x[4] - 1) > x[2]) for x in pois], all(abs(x[4] - 1) > x[2] for x in pois)))
    ca = []
    for k in CARRY_KS:
        if k > n - 10:
            continue
        H = 2 ** k
        nb, m, va = D['al'][k]
        vs = D['sl'][H][2]
        pa, ps = V_al(n, cnt, k), V_sl(n, cnt, H)
        sea = math.sqrt((2 + 1 / (H * rho)) / nb) * pa
        ses = math.sqrt((2 + 1 / (H * rho)) * 2 * H / 2 ** n) * ps
        tol = 3 * math.sqrt(sea ** 2 + ses ** 2) + dn * pa
        u = H * rho * rho
        ca.append((k, (vs - va) / u, (ps - pa) / u, tol / u, abs((vs - va) - (ps - pa)) <= tol, vs > va))
    out.append(('A3 carry excess', ca, all(x[4] for x in ca)))
    out.append(('A3s carry sign', [(x[0], x[5]) for x in ca], all(x[5] for x in ca)))

    d = parse(datafile)
    mp, ma, mc = parse(mprim), parse(malt), parse(mcram)
    ng = d['ng']
    c2, nbin = chi(d['hist'], mp['hist'], EDGES)
    dof = nbin - 1
    trunc = 2 * chi(ma['hist'], mp['hist'], EDGES)[0] * ng / ma['ng']
    tol = dof + 3 * math.sqrt(2 * dof) + trunc
    c2c = chi(d['hist'], mc['hist'], EDGES)[0]
    out.append(('B1 gap histogram', [(c2, dof, tol, c2c)], c2 <= tol))
    out.append(('B1c plain Cramer rejected', [(c2c, 10 * tol)], c2c > 10 * tol))
    cd, vd = corr(d)
    cp, vp = corr(mp)
    ca_, va_ = corr(ma)
    tv = 3 * vp * math.sqrt(8 / ng) + 2 * abs(va_ - vp)
    tc = 3 / math.sqrt(ng) + 2 * abs(ca_ - cp)
    out.append(('B2 gap variance', [(vd, vp, tv)], abs(vd - vp) <= tv))
    out.append(('B2 lag1 corr', [(cd, cp, tc)], abs(cd - cp) <= tc))
    c2d, c2p, c2a = corr2(d), corr2(mp), corr2(ma)
    tc2 = 3 / math.sqrt(ng) + 2 * abs(c2a - c2p)
    out.append(('B3 lag2 corr', [(c2d, c2p, tc2)], abs(c2d - c2p) <= tc2))
    G = d['maxg']
    E = tail(mp['hist'], G) * ng / mp['ng']
    u = 1 - math.exp(-E)
    out.append(('C1 max gap', [(G, u)], 0.005 <= u <= 0.995))
    Ec = tail(mc['hist'], G) * ng / mc['ng']
    uc = 1 - math.exp(-Ec)
    out.append(('C2 below plain-Cramer median', [(G, uc)], uc > 0.5))
    tr = []
    for key, K in (('t2', 2), ('t4', 4), ('t8', 8), ('tq', 3)):
        o, e, ea = d[key], mp[key], ma[key]
        so, se, sa = sum(o), sum(e), sum(ea)
        c = sum((x - y * so / se) ** 2 / (y * so / se) for x, y in zip(o, e) if y > 0)
        ct = 2 * sum((ya * so / sa - y * so / se) ** 2 / (y * so / se) for ya, y in zip(ea, e) if y > 0)
        dofk = K * K - 1
        tolc = dofk + 3 * math.sqrt(2 * dofk) + ct
        so_ = sum(o[i * K + i] for i in range(K)) / so
        sp = sum(e[i * K + i] for i in range(K)) / se
        sa_ = sum(ea[i * K + i] for i in range(K)) / sa
        tols = 3 * math.sqrt(sp * (1 - sp) / so) + 2 * abs(sa_ - sp)
        rows = [sum(o[i * K:(i + 1) * K]) for i in range(K)]
        sind = sum(r ** 2 for r in rows) / so ** 2
        tr.append((key, c, tolc, c <= tolc, so_, sp, tols, abs(so_ - sp) <= tols, sind))
    out.append(('D1 transitions chi2', [(x[0], x[1], x[2]) for x in tr], all(x[3] for x in tr)))
    out.append(('D2 same-class rate', [(x[0], x[4], x[5], x[6], x[8]) for x in tr], all(x[7] for x in tr)))
    Wp, Wa = wmodel(mprim), wmodel(malt)
    sh = []
    for H in SHAPE_HS:
        nw, m, v, m3, m4 = D['sl'][H]
        so, ko = shape(v, m3, m4)
        sp, kp = shape(*Wp[H])
        sa, ka = shape(*Wa[H])
        ses, sek = pois_se(H * rho, 2 ** n / (2 * H))
        ts = 3 * ses + 2 * abs(sa - sp)
        tk = 3 * sek + 2 * abs(ka - kp)
        sh.append((H, so, sp, ts, abs(so - sp) <= ts, ko, kp, tk, abs(ko - kp) <= tk))
    out.append(('E1 window skew/kurt', sh, sum(1 for x in sh if not (x[4] and x[8])) <= 1))
    dd, dp, da = depthtab(datafile), depthtab(mprim), depthtab(malt)
    c2 = 0
    ct = 0
    dof = 0
    for c in range(2, 8):
        L = int(math.log2(c * n))
        def cells(row):
            return [row[L], row[L + 1], row[L + 2], row[L + 3], sum(row[L + 4:])]
        o, e, ea = cells(dd[c]), cells(dp[c]), cells(da[c])
        so, se, sa = sum(o), sum(e), sum(ea)
        lost = sum(dd[c][:L])
        for x, y, ya in zip(o, e, ea):
            if y <= 0:
                continue
            ey = y * so / se
            c2 += (x - ey) ** 2 / ey
            ct += 2 * (ya * so / sa - ey) ** 2 / ey
        dof += 4
    tol = dof + 3 * math.sqrt(2 * dof) + ct
    out.append(('F1 carry depth of gaps', [(c2, dof, tol)], c2 <= tol))
    return out


def depthtab(f):
    T = {}
    for l in open(f):
        a = l.split()
        if a and a[0] == 'depth':
            T[int(a[1])] = [float(x) for x in a[2:]]
    return T


if __name__ == '__main__':
    n, cnt, datafile, mprim, malt, mcram = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
    for name, rows, ok in evaluate(n, cnt, datafile, mprim, malt, mcram):
        print('n=%d %-28s %s' % (n, name, 'PASS' if ok else 'FAIL'))
        for r in rows:
            print('    ', ' '.join(('%.5g' % x) if isinstance(x, float) else str(x) for x in r))
