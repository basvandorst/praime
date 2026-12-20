def shift1(f):
    r = 0; p = 1; k = 0
    while f:
        if f & 1: r ^= p
        f >>= 1
        p ^= p << 1
    return r
def rev(f, n):
    return int(bin(f)[2:].zfill(n + 1)[::-1], 2)
