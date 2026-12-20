import sys, json
sys.dont_write_bytecode = True
from collections import defaultdict
from eng import pmul, pmod, deg, newton
def inv_mod_tj(r, j):
    m = 1 << j
    acc = 1
    base = pmod(r, m)
    k = (1 << j) - 1
    while k:
        if k & 1:
            acc = pmod(pmul(acc, base), m)
        base = pmod(pmul(base, base), m)
        k >>= 1
    return acc
def deriv(r):
    out = 0
    i = 1
    while (r >> i):
        if (r >> i) & 1 and i % 2 == 1:
            out |= 1 << (i - 1)
        i += 1
    return out
def run(j):
    k = j + 1
    odd = list(range(1, j + 1, 2))
    hist = defaultdict(int)
    for r in range(1, 1 << k, 2):
        ld = pmod(pmul(deriv(r), inv_mod_tj(r, j)), 1 << j)
        B = 0
        for idx, i in enumerate(odd):
            if (ld >> (i - 1)) & 1:
                B |= 1 << idx
        hist[(deg(r), B)] += 1
    top = 1 << (len(odd) - 1)
    for mask in range(1 << (len(odd) - 1)):
        M = mask | top
        c = [0] * k
        for (dr, B), cnt in hist.items():
            c[dr] += -cnt if bin(M & B).count('1') & 1 else cnt
        ls = []
        acc = 0
        for i in range(k - 1):
            acc += c[i]
            ls.append(acc)
        pts = [(i, (x & -x).bit_length() - 1) for i, x in enumerate(ls) if x != 0]
        exps = [odd[b] for b in range(len(odd)) if (M >> b) & 1]
        print(json.dumps({'j': j, 'conductor_exp': k, 'genus': (j - 1) // 2, 'f_exponents': exps,
                          'slopes': [str(s) for s in newton(pts)], 'L*': ls}), flush=True)
for j in range(int(sys.argv[1]), int(sys.argv[2]) + 1, 2):
    run(j)
