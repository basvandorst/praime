import math

GMAX = 1200
GN = 900

def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]

PR = primes_upto(2_000_000)

def s0(z, hmax=2 * GMAX + 10):
    use = PR if z is None else [p for p in PR if p <= z]
    base = 2.0
    for p in use:
        if p > 2:
            base *= p * (p - 2) / (p - 1) ** 2
    small = [p for p in use if 2 < p <= hmax]
    out = [0.0] * (hmax + 1)
    for h in range(1, hmax + 1):
        if h % 2:
            out[h] = -1.0
            continue
        v = base
        for p in small:
            if p > h:
                break
            if h % p == 0:
                v *= (p - 1) / (p - 2)
        out[h] = v - 1.0
    return out

def csq(S0):
    n = len(S0)
    CS = [0.0] * n
    for i in range(1, n):
        CS[i] = CS[i - 1] + S0[i]
    Q = [0.0] * n
    for m in range(2, n):
        Q[m] = Q[m - 1] + CS[m - 1]
    return CS, Q

def pair2(S0, L, gmax=GMAX):
    al = 1 - 1 / L
    k = (1 / L) / al
    CS, Q = csq(S0)
    f = [0.0] * (gmax + 1)
    for g in range(2, gmax + 1, 2):
        f[g] = (1 / L) * al ** (g - 1) * ((1 + S0[g]) - k * 2 * CS[g - 1] + k * k * Q[g - 1])
    return f

def pair3(S0, L, gmax=GMAX):
    al = 1 - 1 / L
    k = (1 / L) / al
    CS, Q = csq(S0)
    F = {}
    for g1 in range(2, gmax + 1, 2):
        for g2 in range(2, gmax + 2 - g1, 2):
            G = g1 + g2
            c1, c2 = CS[g1 - 1], CS[g2 - 1]
            lead = 1 + S0[g1] + S0[g2] + S0[G]
            lin = 2 * CS[G - 1] - S0[g1] - S0[g2] + c1 + c2
            quad = Q[G - 1] - c1 - c2
            F[g1, g2] = (1 / L) ** 2 * al ** (G - 2) * (lead - k * lin + k * k * quad)
    return F

_S3 = {}

def sing3(gmax=GN):
    if gmax in _S3:
        return _S3[gmax]
    ps = [p for p in PR if p <= gmax]
    tail = 0.0
    for p in PR:
        if p > gmax:
            tail += math.log((1 - 3 / p) / (1 - 1 / p) ** 3)
    lf = {p: [math.log(max(1 - nu / p, 1e-300) / (1 - 1 / p) ** 3) for nu in range(4)] for p in ps}
    out = {}
    for g1 in range(2, gmax + 1, 2):
        for g2 in range(2, gmax + 2 - g1, 2):
            G = g1 + g2
            s = tail
            for p in ps:
                a = g1 % p
                b = G % p
                nu = 1 + (a != 0) + (b != 0 and b != a)
                s += lf[p][nu]
            out[g1, g2] = math.exp(s) if s > -600 else 0.0
    _S3[gmax] = out
    return out

def normalize1(f):
    s = sum(f)
    return [x / s for x in f]

def normalize2(F):
    s = sum(F.values())
    return {k: v / s for k, v in F.items()}

def naive(L, S0i):
    al = 1 - 1 / L
    f = [0.0] * (GMAX + 1)
    for g in range(2, GMAX + 1, 2):
        f[g] = (1 + S0i[g]) * al ** (g - 1)
    S3 = sing3()
    F = {k: v * al ** (k[0] + k[1] - 2) for k, v in S3.items()}
    return normalize1(f), normalize2(F)

def cramer(L):
    f = [0.0] * (GMAX + 1)
    for g in range(2, GMAX + 1, 2):
        f[g] = (2 / L) * (1 - 2 / L) ** (g / 2 - 1)
    f = normalize1(f)
    F = {}
    for g1 in range(2, GMAX + 1, 2):
        for g2 in range(2, GMAX + 2 - g1, 2):
            F[g1, g2] = f[g1] * f[g2]
    return f, F

def read_model(path):
    out = {}
    cur = None
    for line in open(path):
        t = line.split()
        if t[0] == 'K':
            cur = {'L': float(t[1]), 'z': int(t[3]), 'J': {}}
            out[round(float(t[1]), 6)] = cur
        elif t[0] == 'S':
            cur['S'] = [float(x) for x in t[1:]]
        elif t[0] == 'M':
            m = [0.0] * 401
            for i, x in enumerate(t[1:]):
                m[2 * (i + 1)] = float(x)
            cur['M'] = m
        elif t[0] == 'J':
            a = int(t[1])
            for i, x in enumerate(t[2:]):
                cur['J'][a, 2 * (i + 1)] = float(x)
    return out

def read_counts(path):
    H = [0] * 4001
    J = {}
    C = []
    for line in open(path):
        t = line.split()
        if t[0] == 'C':
            C.append([int(x) for x in t[1:]])
        elif t[0] == 'H':
            for kv in t[1:]:
                g, c = kv.split(':')
                H[int(g)] = int(c)
        elif t[0] == 'J':
            a = int(t[1])
            for i, x in enumerate(t[2:]):
                J[a, 2 * (i + 1)] = int(x)
    return H, J, C
