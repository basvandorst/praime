import sys
from tp import params, rows, hodge, newton_vals, tp_p
from zcheck_field import field

def run(fn):
    tot = agree = fails = agree_att = 0
    dis = []
    q = None
    for q0, d, Pc, j, osz, even, vals in rows(fn):
        if q is None:
            q = q0
            p, r = params(q)
            A, Mt = field(q)
            NEG = [[b for b in range(q) if A[a][b] == 0][0] for a in range(q)]
            def fpow(x, e):
                y = 1
                for _ in range(e):
                    y = Mt[y][x]
                return y
            FINV = [fpow(x, p ** (r - 1)) for x in range(q)]
            INV = [next((b for b in range(q) if Mt[a][b] == 1), 0) for a in range(q)]
            cache = {}
        N = q ** d - 1
        if j % (N // (q - 1)):
            continue
        c = j // (N // (q - 1))
        P = [(Pc // q ** i) % q for i in range(d)] + [1]
        def ppow(s):
            out = [1]
            for _ in range(s):
                nxt = [0] * (len(out) + len(P) - 1)
                for i, x in enumerate(out):
                    if x:
                        for k, y in enumerate(P):
                            nxt[i + k] = A[nxt[i + k]][Mt[x][y]]
                out = nxt
            return out
        dim = lambda b: -(-d * b // (q - 1)) - 1
        def nextb(b):
            return next(b2 for b2 in range(1, q - 1) if (p * b2 - b) % (q - 1) == 0)
        def step(v, b):
            b2 = nextb(b)
            s = (p * b2 - b) // (q - 1)
            g = ppow(s)
            coef = lambda e: g[e] if 0 <= e < len(g) else 0
            w = []
            for a2 in range(1, dim(b2) + 1):
                acc = 0
                for a, x in enumerate(v, start=1):
                    if x:
                        acc = A[acc][FINV[Mt[x][coef(p * a2 - a)]]]
                w.append(acc)
            return w, b2
        def phi(v, b):
            for _ in range(r):
                v, b = step(v, b)
            return v
        def rank(rowsm):
            m = [row[:] for row in rowsm]
            rk = 0
            ncol = len(m[0]) if m else 0
            for col in range(ncol):
                piv = next((i for i in range(rk, len(m)) if m[i][col]), None)
                if piv is None:
                    continue
                m[rk], m[piv] = m[piv], m[rk]
                iv = INV[m[rk][col]]
                for i in range(len(m)):
                    if i != rk and m[i][col]:
                        f = Mt[m[i][col]][iv]
                        m[i] = [A[x][NEG[Mt[f][y]]] for x, y in zip(m[i], m[rk])]
                rk += 1
            return rk
        def stable(b):
            n = dim(b)
            if n == 0:
                return 0
            vecs = [[1 if i == k else 0 for i in range(n)] for k in range(n)]
            for _ in range(n):
                vecs = [phi(v, b) for v in vecs]
            return rank(vecs)
        def minorbit(b):
            m, x = dim(b), b
            for _ in range(r):
                x = nextb(x)
                m = min(m, dim(x))
            return m
        def allranks(b0):
            b, path = b0, []
            for _ in range(r):
                path.append(b)
                b = nextb(b)
            for start in path:
                n = dim(start)
                if n == 0:
                    continue
                vecs = [[1 if i == k else 0 for i in range(n)] for k in range(n)]
                b, mn = start, n
                for _ in range(r * max(1, n)):
                    vecs = [step(v, b)[0] for v in vecs]
                    b = nextb(b)
                    mn = min(mn, dim(b))
                    if mn == 0:
                        break
                    if rank(vecs) != mn:
                        return False
            return True
        key = (Pc, c)
        if key not in cache:
            cache[key] = all((allranks(b) if MODE == 'all' else stable(b) == minorbit(b)) for b in (c, q - 1 - c))
        pred = cache[key]
        deg, h = hodge(q, d, j)
        npv = newton_vals(vals)
        isq = all(npv[x] == tp_p(x, h) for x in range(deg + 1))
        sl = [npv[m] - npv[m - 1] for m in range(1, deg + 1)]
        att = sl.count(0) == min(h) and sl.count(r) == deg - max(h)
        agree_att += pred == att
        tot += 1
        fails += not isq
        agree += pred == isq
        if pred != isq and len(dis) < 5:
            dis.append((Pc, j, c, isq, pred))
    print(f"CMQ {fn}: norm-character pairs {tot} NP!=TP {fails} agree {agree} disagree {tot-agree} {dis} | CRIT==attained {agree_att}/{tot}")

MODE = sys.argv[1]
for fn in sys.argv[2:]:
    run(fn)
