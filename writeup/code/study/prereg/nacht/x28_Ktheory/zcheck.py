import cmath
import math
import sys

sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x28_Ktheory')
from kth import BERN, PI, char_sums, char_value, poch


def hurwitz_c(s, x, N=200):
    y = N + x
    v = sum((n + x) ** -s for n in range(N)) + y ** (1 - s) / (s - 1) + y ** -s / 2
    for j, b in enumerate(BERN, start=1):
        v += b / math.factorial(2 * j) * poch(s, 2 * j - 1) * y ** (-s - 2 * j + 1)
    return v


def lfun(chi, q, s):
    return q ** -s * sum(chi(a) * hurwitz_c(s, a / q) for a in range(1, q) if chi(a) != 0)


def zeros(chi, q, tmax, step=0.02):
    zs = []
    ts = [-tmax + step * i for i in range(int(2 * tmax / step) + 1)]
    vals = [abs(lfun(chi, q, complex(0.5, t))) for t in ts]
    for i in range(1, len(ts) - 1):
        if vals[i] < vals[i - 1] and vals[i] < vals[i + 1]:
            s = complex(0.5, ts[i])
            for _ in range(30):
                f = lfun(chi, q, s)
                d = (lfun(chi, q, s + 1e-6) - lfun(chi, q, s - 1e-6)) / 2e-6
                s -= f / d
                if abs(f / d) < 1e-12 or abs(s - complex(0.5, ts[i])) > 0.5:
                    break
            if abs(s - complex(0.5, ts[i])) < 0.5 and abs(lfun(chi, q, s)) < 1e-8 and abs(s.real - 0.5) < 1e-6:
                zs.append(s)
    out = []
    for z in zs:
        if all(abs(z - w) > 1e-6 for w in out):
            out.append(z)
    return out


def check(primes, ks, tmax):
    q = math.prod(primes)
    chi = lambda n: char_value(ks, primes, n)
    a = 0 if chi(q - 1).real > 0 else 1
    zs = zeros(chi, q, tmax)
    sgn = 1 if a == 0 else -1
    s2 = sI = 0.0
    for r in zs:
        g = r.imag
        m2 = 1 / abs(r) ** 2
        B = PI * (0.25 + g * g) / (2 * math.cosh(PI * g))
        I = 2 - 2 * (1 / (r + 1)).real + 2 * sgn * (1 / (r + 1)).real - 2 * sgn * B
        s2 += 2 * m2
        sI += I * m2
    tail = 2 * sum(2 / (t * t) * math.log(q * t / (2 * PI)) / (2 * PI) * 0.01 for t in [tmax + 0.005 + 0.01 * i for i in range(200000)])
    _, _, S2, SI = char_sums(primes, ks)
    print(f"q {q} ks {ks} parity {a}: {len(zs)} zeros |g|<{tmax}, lowest {min(abs(z.imag) for z in zs):.4f}")
    print(f"   zero sum 2/|rho|^2 {s2:.5f} + tail {tail:.5f} = {s2 + tail:.5f}   closed form 4R(1) {S2:.5f}")
    print(f"   zero sum I/|rho|^2 {sI:.5f} + tail {tail:.5f} = {sI + tail:.5f}   closed form S_I {SI:.5f}")


check([11], [5], 30)
check([7], [1], 30)
check([5, 11], [1, 3], 25)
