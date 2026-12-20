import cmath, sys
from math import log2

def mulmod(a, b, K):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r & ((1 << K) - 1)

def exps(K):
    return {m: (K - 1).bit_length() - (m).bit_length() + (1 if ((K - 1) >> ((K - 1).bit_length() - m.bit_length())) >= m else 0) for m in range(1, K, 2)}

def emax(K, m):
    e, j = 0, m
    while j < K:
        e += 1; j *= 2
    return e

def inv_1_plus(j, K):
    r, p = 1, 1 << j
    x = p
    while x < (1 << K):
        r ^= x
        x = mulmod(x, p, K) if x else 0
        if x == 0: break
    return r

def dlog(u, K, INV):
    a = {}
    while u != 1:
        low = u ^ 1
        j = (low & -low).bit_length() - 1
        m, k = j, 0
        while m % 2 == 0: m //= 2; k += 1
        a[m] = a.get(m, 0) + (1 << k)
        u = mulmod(u, INV[j], K)
    return a

def setup(K):
    E = {m: emax(K, m) for m in range(1, K, 2)}
    INV = {j: inv_1_plus(j, K) for j in range(1, K)}
    G = [u for u in range(1, 1 << K, 2)]
    D = {u: dlog(u, K, INV) for u in G}
    ms = sorted(E)
    chars = [()]
    for m in ms:
        chars = [c + (x,) for c in chars for x in range(2 ** E[m])]
    return E, ms, G, D, chars

def chi_val(c, a, E, ms):
    s = 0.0
    for idx, m in enumerate(ms):
        if c[idx]: s += c[idx] * a.get(m, 0) / 2 ** E[m]
    return cmath.exp(2j * cmath.pi * s)

def L_coeffs(c, K, E, ms, G, D):
    A = [0j] * K
    for u in G:
        A[u.bit_length() - 1] += chi_val(c, D[u], E, ms)
    return A

def psi_seq(A, nmax):
    P = [0j] * (nmax + 1)
    for n in range(1, nmax + 1):
        s = n * (A[n] if n < len(A) else 0)
        for k in range(1, n):
            if n - k < len(A): s -= P[k] * A[n - k]
        P[n] = s
    return P

def mobius(n):
    r, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    return -r if m > 1 else r

def class_counts(K, nlist):
    E, ms, G, D, chars = setup(K)
    nmax = max(nlist)
    cidx = {c: i for i, c in enumerate(chars)}
    PSI = []
    for c in chars:
        if not any(c):
            PSI.append([0j] + [complex(2 ** n - 1) for n in range(1, nmax + 1)])
            continue
        PSI.append(psi_seq(L_coeffs(c, K, E, ms, G, D), nmax))
    def power(c, k):
        return tuple((c[i] * k) % 2 ** E[m] for i, m in enumerate(ms))
    memo = {}
    def pi(n, ci):
        key = (n, ci)
        if key in memo: return memo[key]
        c = chars[ci]
        s = PSI[ci][n]
        for d in range(1, n):
            if n % d == 0:
                s -= d * pi(d, cidx[power(c, n // d)])
        memo[key] = s / n
        return memo[key]
    out = {}
    for n in nlist:
        pis = [pi(n, i) for i in range(len(chars))]
        cnt = {}
        for u in G:
            a = D[u]
            s = sum(chi_val(c, a, E, ms).conjugate() * pis[i] for i, c in enumerate(chars))
            cnt[u] = s / len(G)
        out[n] = cnt
    return out, (E, ms, G, D, chars, PSI)
