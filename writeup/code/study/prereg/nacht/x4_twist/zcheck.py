import sys
from tp import params, rows, hodge, newton_vals, tp_p
from lawg import Gg
MOD = {4: [1, 1], 8: [1, 1, 0], 9: [1, 0], 16: [1, 1, 0, 0], 25: [2, 1], 27: [1, 2, 0]}

def field(q):
    p, r = params(q)
    mod = MOD.get(q, [0])
    dig = lambda x: [(x // p ** i) % p for i in range(r)]
    und = lambda v: sum(c * p ** i for i, c in enumerate(v))
    A = [[und([(x + y) % p for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
    M = [[0] * q for _ in range(q)]
    for a in range(q):
        for b in range(q):
            da, db = dig(a), dig(b)
            C = [0] * (2 * r)
            for i in range(r):
                for k in range(r):
                    C[i + k] = (C[i + k] + da[i] * db[k]) % p
            for i in range(2 * r - 2, r - 1, -1):
                c = C[i]
                C[i] = 0
                for k in range(r):
                    C[i - r + k] = (C[i - r + k] - c * mod[k]) % p
            M[a][b] = und(C[:r])
    return A, M

fn = sys.argv[1]
data = {}
for q, d, P, j, osz, even, vals in rows(fn):
    data.setdefault(P, []).append((j, even, vals))
p, r = params(q)
A, Mt = field(q)
NEG = [[b for b in range(q) if A[a][b] == 0][0] for a in range(q)]
Q = q ** d
N = Q - 1
dec = lambda x: [(x // q ** i) % q for i in range(d)]
enc = lambda v: sum(c * q ** i for i, c in enumerate(v))
agree = total = 0
dis = []
nfail = 0
for P, rws in data.items():
    Pc = dec(P) + [1]
    def mul(u, v):
        a, b = dec(u), dec(v)
        t = [0] * (2 * d - 1)
        for i in range(d):
            if a[i]:
                for k in range(d):
                    t[i + k] = A[t[i + k]][Mt[a[i]][b[k]]]
        for i in range(2 * d - 2, d - 1, -1):
            c = t[i]
            if c:
                for k in range(d + 1):
                    t[i - d + k] = A[t[i - d + k]][NEG[Mt[c][Pc[k]]]]
        return enc(t[:d])
    for g in range(q, Q):
        x = 1; log = {}; ok = True
        for e in range(N):
            if x in log:
                ok = False
                break
            log[x] = e
            x = mul(x, g)
        if ok:
            break
    ex = [0] * N
    for x, e in log.items():
        ex[e] = x
    add = lambda u, v: enc([A[a][b] for a, b in zip(dec(u), dec(v))])
    def Z(k):
        n = Gg(k, q, d)
        s = 0
        for f in range(q ** n):
            s = add(s, ex[(log[f + q ** n] * k) % N])
        return s
    for j, even, vals in rws:
        deg, h = hodge(q, d, j)
        npv = newton_vals(vals)
        isq = all(npv[x] == tp_p(x, h) for x in range(deg + 1))
        pred = Z(N - j) == 0 or Z(j) == 0
        total += 1
        nfail += not isq
        agree += (pred == (not isq))
        if pred == isq:
            dis.append((P, j))
print(f"X4 {fn}: q={q} d={d} P={len(data)} pairs={total} NP!=TP {nfail} agree={agree} disagree={len(dis)} {dis[:5]}")
