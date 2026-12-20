import cmath
import math
from lfun import primitive_data

B2K = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510, 43867 / 798, -174611 / 330]


def hurwitz(s, a, N=40):
    z = sum((n + a) ** (-s) for n in range(N))
    w = N + a
    z += w ** (1 - s) / (s - 1) + w ** (-s) / 2
    fac = s
    term_pow = w ** (-s - 1)
    for k, b in enumerate(B2K, start=1):
        z += b / math.factorial(2 * k) * fac * term_pow
        fac *= (s + 2 * k - 1) * (s + 2 * k)
        term_pow /= w * w
    return z


def lval(row, q, s):
    return q ** (-s) * sum(row[a] * hurwitz(s, a / q) for a in range(1, q) if row[a] != 0)


def clgamma(z):
    r = 0j
    while abs(z) < 15:
        r -= cmath.log(z)
        z += 1
    z2 = 1 / (z * z)
    return r + (z - 0.5) * cmath.log(z) - z + 0.5 * math.log(2 * math.pi) + (1 / z) * (1 / 12 - z2 * (1 / 360 - z2 * (1 / 1260 - z2 / 1680)))


def hardy(row, q, a, ts):
    vals = []
    for t in ts:
        s = 0.5 + 1j * t
        F = lval(row, q, s) * cmath.exp(1j * t / 2 * math.log(q / math.pi) + 1j * clgamma((s + a) / 2).imag)
        vals.append(F)
    ph = cmath.phase(sum(v * v for v in vals)) / 2
    return [(v * cmath.exp(-1j * ph)).real for v in vals], [abs((v * cmath.exp(-1j * ph)).imag) / (abs(v) + 1e-30) for v in vals]


def zeros_of(p, tmax=12.0, step=0.02):
    ts = [i * step - tmax for i in range(int(2 * tmax / step) + 1)]
    re, im = hardy(p['row'], p['q'], p['parity'], ts)
    zs = []
    for i in range(len(ts) - 1):
        if re[i] == 0 or re[i] * re[i + 1] < 0:
            lo, hi = ts[i], ts[i + 1]
            flo = re[i]
            for _ in range(30):
                mid = (lo + hi) / 2
                fm = hardy(p['row'], p['q'], p['parity'], [mid])[0][0] if False else None
                break
            zs.append(ts[i] - re[i] * (ts[i + 1] - ts[i]) / (re[i + 1] - re[i]))
    return zs, max(im)


if __name__ == '__main__':
    prims = primitive_data(8)
    for p in prims:
        if p['q'] in (4, 3):
            zs, err = zeros_of(p)
            print(p['q'], p['idx'], [round(z, 4) for z in zs if z > 0], 'imag residue', err)
