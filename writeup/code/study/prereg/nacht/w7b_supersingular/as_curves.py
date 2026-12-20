import sys, json
sys.dont_write_bytecode = True
from fractions import Fraction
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
    m = 1 << k
    units = [r for r in range(1, m) if r & 1]
    logd = {}
    for r in units:
        ri = inv_mod_tj(r, j)
        assert pmod(pmul(r, ri), 1 << j) == 1
        logd[r] = pmod(pmul(deriv(r), ri), 1 << j)
    for mask in range(1 << ((j - 1) // 2)):
        f = 1 << j
        for b in range((j - 1) // 2):
            if (mask >> b) & 1:
                f |= 1 << (2 * b + 1)
        chi = {}
        for r in units:
            s = 0
            for i in range(1, j + 1):
                if (f >> i) & 1:
                    s ^= (logd[r] >> (i - 1)) & 1
            chi[r] = -1 if s else 1
        c = [0] * k
        for r in units:
            c[deg(r)] += chi[r]
        assert c[k - 1] != 0
        ls = []
        acc = 0
        for i in range(k - 1):
            acc += c[i]
            ls.append(acc)
        assert sum(c) == 0
        pts = []
        for i, x in enumerate(ls):
            if x != 0:
                pts.append((i, (x & -x).bit_length() - 1))
        sl = newton(pts)
        exps = [i for i in range(1, j + 1) if (f >> i) & 1]
        print(json.dumps({'j': j, 'conductor_exp': k, 'genus': (j - 1) // 2, 'f_exponents': exps,
                          'slopes': [str(s) for s in sl], 'L*': ls}), flush=True)
for j in range(int(sys.argv[1]), int(sys.argv[2]) + 1, 2):
    run(j)
