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

