import sys
from tp import params, rows, hodge, newton_vals, tp_p

def polypow(P, c, p):
    out = [1]
    for _ in range(c):
        nxt = [0] * (len(out) + len(P) - 1)
        for i, x in enumerate(out):
            if x:
                for k, y in enumerate(P):
                    nxt[i + k] = (nxt[i + k] + x * y) % p
        out = nxt
    return out

def detmod(M, p):
    M = [row[:] for row in M]
    n = len(M)
    det = 1
    for col in range(n):
        piv = next((i for i in range(col, n) if M[i][col] % p), None)
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        det = det * M[col][col] % p
        inv = pow(M[col][col], p - 2, p)
        for i in range(col + 1, n):
            f = M[i][col] * inv % p
            if f:
                for k in range(col, n):
                    M[i][k] = (M[i][k] - f * M[col][k]) % p
    return det % p

def cm_det(P, c, q, d):
    p = q
    g = polypow(P, c, p)
    f = -(-d * c // (q - 1)) - 1
    coef = lambda e: g[e] if 0 <= e < len(g) else 0
    M = [[coef(p * a2 - a1) for a2 in range(1, f + 1)] for a1 in range(1, f + 1)]
    return detmod(M, p) if f else 1

for fn in sys.argv[1:]:
    tot = agree = both = 0; dis = []; fails = 0
    for q, d, Pc, j, osz, even, vals in rows(fn):
        p, r = params(q)
        if r != 1:
            break
        N = q ** d - 1
        if j % (N // (q - 1)):
            continue
        c = j // (N // (q - 1))
        deg, h = hodge(q, d, j)
        npv = newton_vals(vals)
        isq = all(npv[x] == tp_p(x, h) for x in range(deg + 1))
        P = [(Pc // q ** i) % q for i in range(d)] + [1]
        d1 = cm_det(P, c, q, d) != 0
        d2 = cm_det(P, q - 1 - c, q, d) != 0
        tot += 1; fails += not isq
        both += d1 == d2
        agree += (d1 and d2) == isq
        if (d1 and d2) != isq and len(dis) < 5:
            dis.append((Pc, j, c, isq, d1, d2))
    print(f"CM {fn}: norm-character pairs {tot} NP!=TP {fails} agree {agree} det(c)==det(q-1-c) nonzero-status agreement {both}/{tot} {dis}")
