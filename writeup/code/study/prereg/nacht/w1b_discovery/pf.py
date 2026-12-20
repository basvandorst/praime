def deg(a): return a.bit_length() - 1
def pmod(a, b):
    db = deg(b)
    while a and deg(a) >= db:
        a ^= b << (deg(a) - db)
    return a
def pdiv(a, b):
    q = 0; db = deg(b)
    while a and deg(a) >= db:
        s = deg(a) - db; q ^= 1 << s; a ^= b << s
    return q, a
def factor(a):
    out = []; p = 2
    while a > 1 and deg(a) >= 1:
        if p.bit_length() - 1 > deg(a): break
        q, r = pdiv(a, p)
        if r == 0:
            out.append(p); a = q
        else:
            p += 1
    if a > 1: out.append(a)
    return out
def ps(a):
    t = [('t^%d' % i if i > 1 else ('t' if i == 1 else '1')) for i in range(deg(a), -1, -1) if a >> i & 1]
    return '+'.join(t)
