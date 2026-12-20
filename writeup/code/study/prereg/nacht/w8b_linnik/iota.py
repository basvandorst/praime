from ss import irr_list, pmod
def pmul(a, b):
    x = 0
    while b:
        if b & 1: x ^= a
        a <<= 1; b >>= 1
    return x
def pinv(a, m):
    r0, r1, s0, s1 = m, a, 0, 1
    while r1:
        q = 0
        while r0 and r0.bit_length() >= r1.bit_length():
            sh = r0.bit_length() - r1.bit_length()
            q ^= 1 << sh; r0 ^= r1 << sh
        r0, r1 = r1, r0
        s0, s1 = s1, s0 ^ pmul(q, s1)
    return pmod(s0, m)
def recip(m): return int(bin(m)[2:][::-1], 2)
K = 17; D = 13
IR = irr_list(K)
ms = [m for m in IR[D] if recip(m) != m][:10]
bad = tot = 0
for m in ms:
    ms_ = recip(m)
    tinv = pinv(2, ms_)
    def iota(a):
        r, pw = 0, 1
        for i in range(a.bit_length()):
            if (a >> i) & 1: r ^= pw
            pw = pmod(pmul(pw, tinv), ms_)
        return r
    tk = 1
    for _ in range(D): tk = pmod(pmul(tk, 2), ms_)
    for k in range(D, K + 1):
        Na = [0] * (1 << D); Nb = [0] * (1 << D)
        for P in IR[k]:
            Na[pmod(P, m)] += 1
            Nb[pmod(P, ms_)] += 1
        for a in range(1, 1 << D):
            tot += 1
            if Na[a] != Nb[pmod(pmul(tk, iota(a)), ms_)]: bad += 1
        tk = pmod(pmul(tk, 2), ms_)
print(f"iota law: {bad} exceptions in {tot} (modulus, k, class) cells; moduli {ms}")
