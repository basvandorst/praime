import math
from lfun import characters, primitive_data
from predict import match_primitive, li
from refine import t_coeffs, NORD

prims = primitive_data(60)
co = {(p['q'], p['idx']): t_coeffs(p) for p in prims}
members = {}
for d in range(3, 61):
    lst = []
    for row in characters(d):
        if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
            continue
        lst.append(match_primitive(row, d, prims))
    members[d] = lst


def mean_shape(d, x):
    L = math.log(x)
    c2 = (L * li(math.sqrt(x)) / (2 * math.sqrt(x))) ** 2
    phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
    m = v = 0.0
    for p in members[d]:
        s = sum(c * L ** -n for n, c in enumerate(co[(p['q'], p['idx'])]))
        if p['real']:
            m += s + c2
            v += 2 * s * s - 3 * p['W'] + 4 * c2 * s
        else:
            m += s
            v += 2 * (s * s - p['W'])
    m /= phi
    v /= phi * phi
    return m, m * m / v
