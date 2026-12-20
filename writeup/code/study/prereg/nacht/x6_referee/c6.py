import sys, random
from lfun import polymulmod, find_primitive, build_field, fadd, teich_table, vp_vec, a_fun, lower_hull, np_at

def minpoly(th, d, p, digs, n, g):
    poly = [[1] + [0] * (n - 1)]
    for i in range(d):
        root = digs[(th * p**i) % (p**n - 1)]
        new = [[0] * n for _ in range(len(poly) + 1)]
        for k, c in enumerate(poly):
            new[k + 1] = [(x + y) % p for x, y in zip(new[k + 1], c)]
            prod = polymulmod(c, root, g, p)
            new[k] = [(x - y) % p for x, y in zip(new[k], prod)]
        poly = new
    assert all(all(v == 0 for v in c[1:]) for c in poly)
    return [c[0] for c in poly]

def det_mod(Mx, p):
    M = [row[:] for row in Mx]
    n = len(M)
    det = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] % p), None)
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        det = det * M[col][col] % p
        inv = pow(M[col][col], p - 2, p)
        for r in range(col + 1, n):
            f = M[r][col] * inv % p
            for cc in range(col, n):
                M[r][cc] = (M[r][cc] - f * M[col][cc]) % p
    return det % p

def polpow(P, c, p):
    R = [1]
    for _ in range(c):
        S = [0] * (len(R) + len(P) - 1)
        for i, x in enumerate(R):
            for k, y in enumerate(P):
                S[i + k] = (S[i + k] + x * y) % p
        R = S
    return R

def run(p, d, M, seed):
    rng = random.Random(seed)
    n = d
    Q = p**d
    N = Q - 1
    g = find_primitive(p, n, rng)
    zech = build_field(p, n, g)
    digs = []
    cur = [1] + [0] * (n - 1)
    for e in range(N):
        digs.append(cur)
        cur = polymulmod(cur, [0, 1] + [0] * (n - 2), g, p)
    T = teich_table(p, n, g, M, N)
    mod = p**M
    Fq = [None] + [(k * (N // (p - 1))) % N for k in range(p - 1)]
    thetas = []
    seen = set()
    for e in range(N):
        if e in seen:
            continue
        orb = []
        x = e
        while x not in orb:
            orb.append(x)
            x = (x * p) % N
        seen.update(orb)
        if len(orb) == d:
            thetas.append(e)
    agree = dis = 0
    fails = 0
    for th in thetas:
        P = minpoly(th, d, p, digs, n, g)
        E = []
        for deg in range(d):
            S = [(deg * th) % N]
            for i in range(deg):
                terms = [-1] + [(c + i * th) % N for c in Fq[1:]]
                S = [fadd(x, t, zech, N) for x in S for t in terms]
            E.append(S)
        for c in range(1, p - 1):
            j = c * N // (p - 1)
            even = (j % (p - 1) == 0)
            Lc = []
            for S in E:
                acc = [0] * n
                for e in S:
                    if e < 0:
                        continue
                    row = T[(-j * e) % N]
                    for t in range(n):
                        acc[t] += row[t]
                Lc.append([x % mod for x in acc])
            if even:
                tot = [0] * n
                Ls = []
                for x in Lc:
                    tot = [(u + v) % mod for u, v in zip(tot, x)]
                    Ls.append(list(tot))
                Ls = Ls[:d - 1]
            else:
                Ls = Lc
            D = len(Ls) - 1
            h = a_fun(N - j, p, d)
            vals = [vp_vec(x, p, M) for x in Ls]
            Tp = [max(0, m - h) for m in range(D + 1)]
            hull = lower_hull([(m, vals[m]) for m in range(D + 1)])
            eq = all(abs(np_at(hull, m) - Tp[m]) < 1e-9 for m in range(D + 1))
            size = -(-d * c // (p - 1)) - 1
            Pc = polpow(P, c, p)
            def coef(e):
                return Pc[e] if 0 <= e < len(Pc) else 0
            Mx = [[coef(p * a2 - a1) for a2 in range(1, size + 1)] for a1 in range(1, size + 1)]
            dt = det_mod(Mx, p) if size > 0 else 1
            crit = dt != 0
            if crit == eq:
                agree += 1
            else:
                dis += 1
            if not eq:
                fails += 1
    print(f"C6 q=p={p} d={d} seed={seed} P={len(thetas)} norm-pairs agree={agree} disagree={dis} NP!=TP={fails}", flush=True)

if __name__ == "__main__":
    p, d, M, seed = map(int, sys.argv[1:5])
    run(p, d, M, seed)
