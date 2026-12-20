import math, sys
def pmod(a, g):
    dg = g.bit_length() - 1
    while a and a.bit_length() - 1 >= dg:
        a ^= g << (a.bit_length() - 1 - dg)
    return a
def top(q, g, L):
    k = L - 1
    dg = g.bit_length() - 1
    tp = [pmod(1 << i, g) for i in range(k + 1)]
    best = []
    for a in range(1, q):
        for lam in range(1, 1 << dg):
            lg = 0.0
            for i in range(1, k):
                c = bin(tp[i] & lam).count('1') & 1
                th = math.pi * (a * pow(2, i, q) % q) / q
                v = abs(math.sin(th)) if c else abs(math.cos(th))
                lg += math.log(max(v, 1e-300))
            best.append((lg / math.log(10), a, lam))
    best.sort(reverse=True)
    return best[:2]
for q, g in [(19, 19), (37, 37), (41, 41), (47, 47), (59, 59), (61, 61), (67, 67), (97, 97), (11, 11), (13, 13), (7, 7), (31, 31), (5, 7)]:
    print((q, g), ' '.join('L%d: 10^%.2f (a=%d,lam=%d)' % ((L,) + top(q, g, L)[0]) for L in (26, 30, 34)))
