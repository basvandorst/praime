import math
def irr_list(maxd):
    out = {d: [] for d in range(1, maxd + 1)}
    comp = bytearray(1 << (maxd + 1))
    for d in range(1, maxd + 1):
        for p in range(1 << d, 2 << d):
            if comp[p]:
                continue
            out[d].append(p)
            for e in range(d, maxd - d + 1):
                for q in range(1 << e, 2 << e):
                    x, a, b = 0, p, q
                    while b:
                        if b & 1: x ^= a
                        a <<= 1; b >>= 1
                    comp[x] = 1
    return out
def pmod(a, m):
    dm = m.bit_length()
    while a and a.bit_length() >= dm:
        a ^= m << (a.bit_length() - dm)
    return a
IRR = irr_list(16)
def S(h):
    s = 1.0
    for d, ps in IRR.items():
        for l in ps:
            N = 2.0 ** d
            if pmod(h, l) == 0:
                s *= 1 / (1 - 1 / N)
            else:
                s *= (1 - 2 / N) / (1 - 1 / N) ** 2
    return s
def A(jmax):
    out = []
    for j in range(jmax + 1):
        out.append(2 ** j - sum(S(h) for h in range(1, 1 << j)))
    return out
if __name__ == '__main__':
    a = A(9)
    print("A_j:", [round(x, 4) for x in a])
    print("delta_j:", [round(a[j + 1] - a[j], 4) for j in range(len(a) - 1)])
