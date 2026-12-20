import math


def gammp(a, x):
    if x <= 0:
        return 0.0
    if x < a + 1:
        ap, s, de = a, 1 / a, 1 / a
        for _ in range(10000):
            ap += 1
            de *= x / ap
            s += de
            if abs(de) < abs(s) * 1e-15:
                break
        return s * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b = x + 1 - a
    c = 1 / 1e-300
    d = 1 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        de = d * c
        h *= de
        if abs(de - 1) < 1e-15:
            break
    return 1 - math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def gamma_cdf_mean1(shape, y):
    return gammp(shape, shape * y)


def norm_cdf(z):
    return 0.5 * math.erfc(-z / math.sqrt(2))
