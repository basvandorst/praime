import sys, random

def polymulmod(a, b, g, p):
    n = len(g) - 1
    res = [0] * (2 * n)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] = (res[i + j] + x * y) % p
    for k in range(len(res) - 1, n - 1, -1):
        c = res[k]
        if c:
            for i in range(n + 1):
                res[k - n + i] = (res[k - n + i] - c * g[i]) % p
    return res[:n]

def find_primitive(p, n, rng):
    Q = p**n
    N = Q - 1
    fac = []
    m = N
    f = 2
    while f * f <= m:
        if m % f == 0:
            fac.append(f)
            while m % f == 0:
                m //= f
        f += 1
    if m > 1:
        fac.append(m)
    while True:
        g = [rng.randrange(p) for _ in range(n)] + [1]
        if g[0] == 0:
            continue
        def powX(e):
            r = [1] + [0] * (n - 1)
            b = [0, 1] + [0] * (n - 2) if n > 1 else [g[0] * (p - 1) % p]
            while e:
                if e & 1:
                    r = polymulmod(r, b, g, p)
                b = polymulmod(b, b, g, p)
                e >>= 1
            return r
        one = [1] + [0] * (n - 1)
        if powX(N) != one:
            continue
        if all(powX(N // f) != one for f in fac):
            return g

def build_field(p, n, g):
    Q = p**n
    N = Q - 1
    X = [0, 1] + [0] * (n - 2)
    cur = [1] + [0] * (n - 1)
    digs = []
    log = {}
    for e in range(N):
        digs.append(cur)
        log[tuple(cur)] = e
        cur = polymulmod(cur, X, g, p)
    zech = []
    for e in range(N):
        v = list(digs[e])
        v[0] = (v[0] + 1) % p
        zech.append(log.get(tuple(v), -1))
    return zech

def fadd(a, b, zech, N):
    if a < 0:
        return b
    if b < 0:
        return a
    z = zech[(b - a) % N]
    if z < 0:
        return -1
    return (a + z) % N

def teich_table(p, n, g, M, N):
    mod = p**M
    G = [x % mod for x in g]
    def mul(a, b):
        res = [0] * (2 * n)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    res[i + j] = (res[i + j] + x * y) % mod
        for k in range(2 * n - 1, n - 1, -1):
            c = res[k]
            if c:
                for i in range(n + 1):
                    res[k - n + i] = (res[k - n + i] - c * G[i]) % mod
        return res[:n]
    z = [0, 1] + [0] * (n - 2)
    for _ in range(n * (M + 1)):
        y = [1] + [0] * (n - 1)
        b = z
        e = p
        while e:
            if e & 1:
                y = mul(y, b)
            b = mul(b, b)
            e >>= 1
        z = y
    T = []
    cur = [1] + [0] * (n - 1)
    for e in range(N):
        T.append(cur)
        cur = mul(cur, z)
    assert cur == [1] + [0] * (n - 1)
    return T

def vp_int(x, p, M):
    if x == 0:
        return M
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v

def vp_vec(vec, p, M):
    return min(vp_int(int(x), p, M) for x in vec)

def lsum(m, q, d):
    s = 0
    for _ in range(d):
        s += m % q
        m //= q
    return s

def a_fun(m, q, d):
    N = q**d - 1
    m %= N
    return -(-lsum(m, q, d) // (q - 1)) - 1

def lower_hull(pts):
    h = []
    for pt in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (y2 - y1) * (pt[0] - x1) >= (pt[1] - y1) * (x2 - x1):
                h.pop()
            else:
                break
        h.append(pt)
    return h

def np_at(h, x):
    for (x1, y1), (x2, y2) in zip(h, h[1:]):
        if x1 <= x <= x2:
            return y1 + (y2 - y1) * (x - x1) / (x2 - x1)
    return h[-1][1]

def run(p, r, d, M, nP, seed):
    rng = random.Random(seed)
    q = p**r
    n = r * d
    Q = q**d
    N = Q - 1
    g = find_primitive(p, n, rng)
    zech = build_field(p, n, g)
    T = teich_table(p, n, g, M, N)
    mod = p**M
    Fq = [None] + [(k * (N // (q - 1))) % N for k in range(q - 1)]
    thetas = []
    seen = set()
    for e in range(N):
        if e in seen:
            continue
        orb = []
        x = e
        while x not in orb:
            orb.append(x)
            x = (x * q) % N
        for y in orb:
            seen.add(y)
        if len(orb) == d:
            thetas.append(e)
    if nP and nP < len(thetas):
        thetas = rng.sample(thetas, nP)
    orbits = []
    seenj = set()
    for j in range(1, N):
        if j in seenj:
            continue
        x = j
        while x not in seenj:
            seenj.add(x)
            x = (x * p) % N
        orbits.append(j)
    stats = dict(pairs=0, coef_viol=0, end_mismatch=0, np_eq_tp=0, np_below_tp=0, Lone_fail=0, wrongsign_viol=0, c2_viol=0, c3_viol=0, attained_not_eq=0)
    examples = []
    for th in thetas:
        E = []
        for deg in range(d):
            S = [(deg * th) % N]
            for i in range(deg):
                terms = [-1] + [(c + i * th) % N for c in Fq[1:]]
                S = [fadd(x, t, zech, N) for x in S for t in terms]
            hist = {}
            for x in S:
                hist[x] = hist.get(x, 0) + 1
            E.append(hist)
        for j in orbits:
            even = (j % (q - 1) == 0)
            Lc = []
            for hist in E:
                acc = [0] * n
                for e, c in hist.items():
                    if e < 0:
                        continue
                    row = T[(-j * e) % N]
                    for t in range(n):
                        acc[t] += c * row[t]
                Lc.append([x % mod for x in acc])
            if even:
                tot = [0] * n
                Ls = []
                for x in Lc:
                    tot = [(u + v) % mod for u, v in zip(tot, x)]
                    Ls.append(list(tot))
                if vp_vec(Ls[d - 1], p, M) < M:
                    stats['Lone_fail'] += 1
                Ls = Ls[:d - 1]
            else:
                Ls = Lc
            D = len(Ls) - 1
            k = N - j
            h = [a_fun(pow(p, i) * k, q, d) for i in range(r)]
            hw = [a_fun(pow(p, i) * j, q, d) for i in range(r)]
            vals = [vp_vec(x, p, M) for x in Ls]
            Tp = [sum(max(0, m - hh) for hh in h) for m in range(D + 1)]
            Tw = [sum(max(0, m - hh) for hh in hw) for m in range(D + 1)]
            stats['pairs'] += 1
            if any(vals[m] < Tp[m] for m in range(D + 1)):
                stats['coef_viol'] += 1
                if len(examples) < 5:
                    examples.append(('viol', th, j, vals, Tp))
            if any(vals[m] < Tw[m] for m in range(D + 1)):
                stats['wrongsign_viol'] += 1
            if vals[D] != Tp[D]:
                stats['end_mismatch'] += 1
                if len(examples) < 5:
                    examples.append(('end', th, j, vals, Tp))
            hull = lower_hull([(m, vals[m]) for m in range(D + 1)])
            if all(abs(np_at(hull, m) - Tp[m]) < 1e-9 for m in range(D + 1)):
                stats['np_eq_tp'] += 1
            eq = all(abs(np_at(hull, m) - Tp[m]) < 1e-9 for m in range(D + 1))
            verts = sorted(set(x for x in h if 0 < x < D))
            if eq != all(vals[x] == Tp[x] for x in verts):
                stats['c2_viol'] += 1
            lo, hi = min(h), max(h)
            att = (lo <= 0 or lo >= D or vals[lo] == 0) and (hi <= 0 or hi >= D or vals[hi] == Tp[hi])
            if r <= 2 and eq != att:
                stats['c3_viol'] += 1
            if att and not eq:
                stats['attained_not_eq'] += 1
            if any(np_at(hull, m) < Tp[m] - 1e-9 for m in range(D + 1)):
                stats['np_below_tp'] += 1
    print(f"q={q} (p={p},r={r}) d={d} M={M} seed={seed} g={g} P_used={len(thetas)} orbits={len(orbits)}", stats, flush=True)
    for ex in examples:
        print("  ", ex)

if __name__ == "__main__":
    p, r, d, M, nP, seed = map(int, sys.argv[1:7])
    run(p, r, d, M, nP, seed)
