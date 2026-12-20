import sys, random
from fractions import Fraction
from collections import defaultdict
from beta_exact import beta_of_L, deg2, pdiv2, pmod2, gcd2

def pmul2(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r

def binom2(n, k): return 1 if (k & ~n) == 0 else 0

def newton_vals(Lbits):
    d = deg2(Lbits)
    pts = []
    for k in range(1, d + 1):
        c = 0
        for n in range(k, d + 1):
            if (Lbits >> n) & 1 and binom2(n, k): c ^= 1 << (n - k)
        if c: pts.append((k - 1, -deg2(c)))
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (y2 - y1) * (p[0] - x1) >= (p[1] - y1) * (x2 - x1): hull.pop()
            else: break
        hull.append(p)
    vals = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        vals += [Fraction(-(y2 - y1), x2 - x1)] * (x2 - x1)
    return vals

def sqrt_poly(a):
    r = 0
    for i in range(0, a.bit_length(), 2):
        if (a >> i) & 1: r |= 1 << (i // 2)
    return r

def deriv(a):
    r = 0
    for i in range(1, a.bit_length(), 2):
        if (a >> i) & 1: r |= 1 << (i - 1)
    return r

NF = 12
MOD = 0x1053
Q = 1 << NF
def gmul(a, b):
    r = pmul2(a, b)
    for s in range(r.bit_length() - 1, NF - 1, -1):
        if (r >> s) & 1: r ^= MOD << (s - NF)
    return r
EXP = [0] * (2 * Q); LOG = [0] * Q
x = 1
for i in range(Q - 1):
    EXP[i] = x; LOG[x] = i; x = gmul(x, 2)
assert x == 1 and len(set(EXP[:Q - 1])) == Q - 1
for i in range(Q - 1, 2 * Q): EXP[i] = EXP[i - (Q - 1)]
def M(a, b): return 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]
def I(a): return EXP[(Q - 1 - LOG[a]) % (Q - 1)]
def ev(p, a):
    r = 0
    for i in range(p.bit_length() - 1, -1, -1):
        r = M(r, a)
        if (p >> i) & 1: r ^= 1
    return r
def beta_direct(rs):
    b = 0
    for i in range(len(rs)):
        for j in range(i + 1, len(rs)):
            s = rs[i] ^ rs[j]; b ^= M(M(rs[i], rs[j]), I(M(s, s)))
    return b

def ff_crosscheck(L, N, D):
    fib = defaultdict(list)
    for a in range(Q): fib[ev(L, a)].append(a)
    d = deg2(L); n = bad = 0
    for a, rs in fib.items():
        if len(rs) != d: continue
        Da = ev(D, a)
        if Da == 0: continue
        n += 1
        if beta_direct(rs) != M(ev(N, a), I(Da)): bad += 1
    return n, bad

def show(p):
    if p == 0: return "0"
    return "+".join(("a^%d" % i if i > 1 else ("a" if i == 1 else "1")) for i in range(deg2(p), -1, -1) if (p >> i) & 1)

def main():
    mode = sys.argv[1]
    random.seed(11)
    Ls = []
    if mode == "const":
        for d in (4, 6, 8, 10):
            h = d // 2
            for A in range(1 << h, 2 << h):
                for c in (0, 1):
                    Ls.append(pmul2(A, A) ^ 2 ^ c)
        if len(Ls) > 400: Ls = Ls[:400]
    else:
        for d in range(4, 12):
            for L in range(1 << d, 2 << d):
                if deg2(deriv(L)) >= 1 and (L & 1) == 0: Ls.append(L)
        Ls = random.sample(Ls, 150)
    worst = {}
    cross = [0, 0]
    for idx, L in enumerate(Ls):
        d = deg2(L); A = sqrt_poly(deriv(L)); a = deg2(A)
        vals = newton_vals(L)
        assert len(vals) == d - 1 and sum(vals) == -2 * a, (L, vals)
        assert min(vals) >= -1
        mx = max(vals)
        assert mx <= d - 2 - 2 * a
        termwise = Fraction(-2 - 2 * mx, d)
        N, D = beta_of_L(L)
        qpoly, rem = pdiv2(N, D)
        key = (d, a)
        w = worst.setdefault(key, [0, Fraction(-99), 0, 0, Fraction(0)])
        w[0] += 1
        w[1] = max(w[1], mx)
        w[2] = max(w[2], deg2(qpoly) if qpoly else -1)
        w[3] += (mx == d - 2 - 2 * a)
        w[4] = min(w[4], termwise)
        if idx < 40 or d <= 6:
            n, bad = ff_crosscheck(L, N, D)
            cross[0] += n; cross[1] += bad
        if idx < 12:
            print("L=%s d=%d degA=%d vals=%s  beta = (%s)/(%s)  polypart=%s" % (show(L).replace("a", "x"), d, a,
                  [str(v) for v in vals], show(N), show(D), show(qpoly)))
    print("summary per (d, deg A): count, max v_M(z), max deg of polynomial part of beta (unfolded), #L attaining d-2-2a, min termwise v_inf bound")
    for k in sorted(worst):
        w = worst[k]
        print(k, w[0], str(w[1]), w[2], w[3], str(w[4]))
    print("finite-field crosscheck of exact beta vs direct root formula: fibres", cross[0], "mismatches", cross[1])

main()
