from decimal import Decimal as Dc, getcontext
from fractions import Fraction
getcontext().prec = 40


def best(x, nmax=1000):
    y, p0, q0, p1, q1 = x, 0, 1, 1, 0
    out = (Dc(1), 0, 1)
    for _ in range(40):
        a = int(y)
        p2, q2 = a * p1 + p0, a * q1 + q0
        if q2 > nmax:
            break
        out = (abs(x - Dc(p2) / q2), p2, q2)
        p0, q0, p1, q1 = p1, q1, p2, q2
        fr = y - a
        if fr < Dc(10) ** -35:
            break
        y = 1 / fr
    return out


def load(fn):
    mods = []
    for line in open(fn):
        f = line.split()
        if f[0] == "M":
            mods.append({"d": int(f[1]), "D": int(f[2]), "Nf": [int(x) for x in f[3:]], "chars": {}})
        else:
            mods[-1]["chars"][int(f[1])] = (int(f[2]), [Dc(x) for x in f[4:]])
    return mods


def pairs(th):
    for j in range(len(th)):
        for k in range(j + 1, len(th)):
            ph = th[j] - th[k]
            ph -= int(ph) if ph >= 0 else int(ph) - 1
            yield ph
