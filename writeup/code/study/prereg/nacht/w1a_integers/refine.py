import math
from functools import lru_cache
from lfun import lderiv_at_1, primitive_data

ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942, 4: math.pi ** 4 / 90, 5: 1.0369277551433699, 6: math.pi ** 6 / 945}
NORD = 4


def polygamma(j, x):
    z = (-1) ** (j + 1) * math.factorial(j) * ZETA[j + 1]
    return z if x == 1.0 else z * (2 ** (j + 1) - 1)


def series_div(num, den, n):
    out = []
    for k in range(n):
        v = num[k] - sum(out[i] * den[k - i] for i in range(k))
        out.append(v / den[0])
    return out


def power_sums(p, kmax=NORD + 2):
    q, a, row = p['q'], p['parity'], p['row']
    der = [p['L1'], p['dL1'], p['ddL1']] + [lderiv_at_1(row, q, k) for k in range(3, kmax + 1)]
    coef = [der[k] / math.factorial(k) for k in range(kmax + 1)]
    num = [(k + 1) * coef[k + 1] for k in range(kmax)]
    ll = series_div(num, coef, kmax)
    M = {}
    for k in range(2, kmax + 1):
        j = k - 1
        xi_j = 0.5 ** (j + 1) * polygamma(j, (1 + a) / 2) + math.factorial(j) * ll[j]
        M[k] = (-1) ** (k - 1) / math.factorial(k - 1) * xi_j
    return M


@lru_cache(maxsize=None)
def reduce_ab(i, j):
    if j == 0:
        return {('A', i): 1}
    if i == 0:
        return {('B', j): 1}
    out = {}
    for key, c in list(reduce_ab(i, j - 1).items()) + list(reduce_ab(i - 1, j).items()):
        out[key] = out.get(key, 0) + c
    return out


def mixed_sum(i, j, S, M):
    tot = 0j
    for (kind, k), c in reduce_ab(i, j).items():
        if k == 1:
            tot += c * S / 2
        elif kind == 'B':
            tot += c * M[k]
        else:
            tot += c * M[k].conjugate()
    return tot.real


def t_coeffs(p, nord=NORD):
    M = power_sums(p, nord + 2)
    S = p['S']
    co = [0.0] * (nord + 1)
    for m in range(nord + 1):
        for n in range(nord + 1 - m):
            co[m + n] += math.factorial(m) * math.factorial(n) * mixed_sum(m + 1, n + 1, S, M)
    return co


if __name__ == '__main__':
    from zeros import zeros_of
    for p in primitive_data(59):
        if (p['q'], p['idx']) in ((4, 1), (59, 25), (59, 3), (19, 3)):
            co = t_coeffs(p)
            zs, _ = zeros_of(p, tmax=40, step=0.01)
            Wz = sum(1 / (0.25 + g * g) ** 2 for g in zs)
            Uz = sum(1 / (0.25 + g * g) ** 3 for g in zs)
            print(p['q'], p['idx'], 'S', round(p['S'], 6), 'co', [round(c, 6) for c in co], 'W', round(p['W'], 6), 'Wzeros', round(Wz, 6), 'co2 pred from zeros 2U-3W', round(2 * Uz - 3 * Wz, 6))
