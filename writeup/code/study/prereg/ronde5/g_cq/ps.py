import math

def mobius(n):
    r = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            r = -r
        d += 1
    if n > 1:
        r = -r
    return r

def totient(n):
    r, m, d = n, n, 2
    while d * d <= m:
        if m % d == 0:
            while m % d == 0:
                m //= d
            r -= r // d
        d += 1
    if m > 1:
        r -= r // m
    return r

_ncache = {}
def nirr(q, d):
    key = (q, d)
    if key not in _ncache:
        _ncache[key] = sum(mobius(e) * q ** (d // e) for e in range(1, d + 1) if d % e == 0) // d
    return _ncache[key]

def series_exp(L, K):
    E = [0.0] * (K + 1)
    E[0] = math.exp(L[0])
    for k in range(1, K + 1):
        s = 0.0
        for j in range(1, k + 1):
            if L[j] != 0.0:
                s += j * L[j] * E[k - j]
        E[k] = s / k
    return E

def euler_log(q, local, K, dmin, DMAX=600):
    L = [0.0] * (K + 1)
    for d in range(dmin, DMAX + 1):
        if d * math.log10(q) > 290:
            break
        n = nirr(q, d)
        c0m1, c1 = local(q, d)
        c0 = 1.0 + c0m1
        if d <= K:
            r = c1 / c0
            t = 1.0
            for j in range(1, K // d + 1):
                t *= -r
                L[d * j] += -n * t / j
        L[0] += n * math.log1p(c0m1)
        if d > K and abs(n * c0m1) < 1e-300:
            break
    return L

def polymul(A, B, K):
    C = [0.0] * (K + 1)
    for i, a in enumerate(A):
        if a == 0.0:
            continue
        for j, b in enumerate(B):
            if i + j > K:
                break
            C[i + j] += a * b
    return C

def br(F, q, m, J=90):
    s = sum(F[0:m + 1])
    s += sum(F[m + j] * float(q) ** (-j) for j in range(1, J) if m + j < len(F))
    return s

def euler_series(q, local, K, dmin=1, dsplit=4):
    F = [0.0] * (K + 1)
    F[0] = 1.0
    for d in range(dmin, dsplit):
        n = nirr(q, d)
        c0m1, c1 = local(q, d)
        c0 = 1.0 + c0m1
        coef = []
        t = c0 ** n
        b = 1
        for j in range(0, min(n, K // d) + 1):
            coef.append(math.comb(n, j) * c0 ** (n - j) * c1 ** j)
        new = [0.0] * (K + 1)
        for k in range(K + 1):
            if F[k] == 0.0:
                continue
            for j, cj in enumerate(coef):
                kk = k + d * j
                if kk > K:
                    break
                new[kk] += F[k] * cj
        F = new
    L = euler_log(q, local, K, max(dmin, dsplit))
    return polymul(F, series_exp(L, K), K)
