import bisect
import json
import math
import sys
from g0b import parse


def small_primes(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]


def build(path, out):
    data = parse(path)
    xs = sorted(data)
    xmax = xs[-1]
    pp = []
    for p in small_primes(int(math.isqrt(xmax)) + 1):
        v = p * p
        while v <= xmax:
            pp.append((v, p))
            v *= p
    pp.sort()
    rows = []
    for x in xs:
        L = math.log(x)
        rec = {'x': x, 'pi': data[x]['pi'], 'E_pi': {}, 'E_th': {}, 'E_psi': {}, 'dev': {}, 'devth': {}, 'devpsi': {}}
        hi = bisect.bisect_right(pp, (x, 10 ** 18))
        for d in range(3, 61):
            co = [r for r in range(d) if math.gcd(r, d) == 1]
            phi = len(co)
            N = data[x]['N'][d]
            T = data[x]['T'][d]
            P = list(T)
            for v, p in pp[:hi]:
                P[v % d] += math.log(p)
            for key, arr, scale in (('E_pi', N, L * L / x), ('E_th', T, 1 / x), ('E_psi', P, 1 / x)):
                m = sum(arr[r] for r in co) / phi
                rec[key][d] = sum((arr[r] - m) ** 2 for r in co) * scale
            m = sum(N[r] for r in co) / phi
            rec['dev'][d] = [(N[r] - m) * L / math.sqrt(x) for r in co]
            m = sum(T[r] for r in co) / phi
            rec['devth'][d] = [(T[r] - m) / math.sqrt(x) for r in co]
            m = sum(P[r] for r in co) / phi
            rec['devpsi'][d] = [(P[r] - m) / math.sqrt(x) for r in co]
        rows.append(rec)
    json.dump(rows, open(out, 'w'))


if __name__ == '__main__':
    build(sys.argv[1], sys.argv[2])
