import cmath
import math
import sys
from lfun import characters, primitive_data
from predict import match_primitive

H0 = math.log(10) / 100
MMAX = 150


def cdigamma(z):
    r = 0j
    while abs(z) < 12:
        r -= 1 / z
        z += 1
    z2 = 1 / (z * z)
    return r + cmath.log(z) - 0.5 / z - z2 * (1 / 12 - z2 * (1 / 120 - z2 * (1 / 252 - z2 * (1 / 240 - z2 / 132))))


def gint_table(a, hs, T=1500.0, step=0.004):
    n = int(T / step)
    if n % 2:
        n += 1
    ts = [i * step for i in range(n + 1)]
    w = [(1 if i in (0, n) else (4 if i % 2 else 2)) * step / 3 for i in range(n + 1)]
    base = [w[i] * cdigamma((0.5 + a + 1j * t) / 2).real / (0.25 + t * t) for i, t in enumerate(ts)]
    T2, st2 = 1.0e5, 0.25
    n2 = int((T2 - T) / st2)
    ts2 = [T + i * st2 for i in range(n2 + 1)]
    base2 = [(1 if i in (0, n2) else (4 if i % 2 else 2)) * st2 / 3 * math.log(t / 2) / (t * t) for i, t in enumerate(ts2)]
    out = []
    for h in hs:
        s = sum(b * math.cos(t * h) for b, t in zip(base, ts))
        s += sum(b * math.cos(t * h) for b, t in zip(base2, ts2))
        if h == 0:
            s += (math.log(T2 / 2) + 1) / T2
        out.append(2 * s / (2 * math.pi))
    return out


def mangoldt(n):
    for p in range(2, n + 1):
        if n % p == 0:
            m = n
            while m % p == 0:
                m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0


def main():
    hs = [m * H0 for m in range(MMAX + 1)]
    G = {a: gint_table(a, hs) for a in (0, 1)}
    print("# Gint(0) check: a=0", G[0][0], "digamma(1/2) =", -1.9635100260214235, "; a=1", G[1][0], "digamma(1) =", -0.5772156649015329)
    prims = primitive_data(60)
    R = {}
    for p in prims:
        q, a = p['q'], p['parity']
        row = p['row']
        L1 = p['dL1'] / p['L1']
        vals = []
        for m, h in enumerate(hs):
            x = math.exp(h)
            P = sum(mangoldt(n) * row[n % q] * (1 - x / n) for n in range(2, int(math.ceil(x))) if n < x)
            r = math.exp(-h / 2) * (math.log(q / math.pi) + L1.conjugate() + x * L1) + G[a][m] - math.exp(-h / 2) * P
            vals.append(r)
        R[(q, p['idx'])] = (p, vals)
        if abs(vals[0].real - p['S']) > 1e-6:
            print("# R(0) != S for", q, p['idx'], vals[0], p['S'])
    print("# d then SF_pred(d, m) for m = 0..%d (h = m ln10/100), SF = (1/phi) sum_chi (2S - 2 Re R(h))" % MMAX)
    for d in range(3, 61):
        phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
        sf = [0.0] * (MMAX + 1)
        for row in characters(d):
            if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
                continue
            p = match_primitive(row, d, prims)
            vals = R[(p['q'], p['idx'])][1]
            for m in range(MMAX + 1):
                sf[m] += (2 * p['S'] - 2 * vals[m].real) / phi
        print(d, " ".join(f"{v:.6f}" for v in sf))


if __name__ == "__main__":
    main()
