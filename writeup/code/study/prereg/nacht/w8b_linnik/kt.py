import math, sys
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063]
A += [A[-1] + i + 1 for i in range(20)]
def mob(n):
    r, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0: return 0
            r = -r
        p += 1
    return -r if n > 1 else r
def I(n): return sum(mob(d) * 2 ** (n // d) for d in range(1, n + 1) if n % d == 0) // n
def kt(D, nmax, cross=True):
    Phi = 2 ** D - 1
    W = Phi - sum(I(k) for k in range(1, D))
    out = {}
    nu = V = 0.0
    mus = {}
    for k in range(D, nmax + 1):
        j = k - D
        mu = (I(k) - (1 if k == D else 0)) / Phi
        mus[k] = mu
        nu += mu
        V += mu * (1 - A[j] / k)
        if cross:
            for k0 in range(D, k):
                V += 2 * (-mus[k0] * (A[j + 1] - A[j]) / k)
        r = V / nu
        lp = nu * nu / (nu - V) * math.log(r) if r < 1 else -nu
        out[k] = W * math.exp(lp)
    return out
if __name__ == '__main__':
    D = int(sys.argv[1])
    a, b = kt(D, D + 8), kt(D, D + 8, False)
    for k in a: print(k, round(a[k], 3), round(b[k], 3))
