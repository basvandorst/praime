import math
import sys
from lfun import characters, primitive_data
from predict import match_primitive, char_noise, li
from refine import t_coeffs, NORD


def window(k0, k1):
    xs = [round(10 ** (6 + k / 100)) for k in range(k0, k1 + 1)]
    Ls = [math.log(x) for x in xs]
    invL = [sum(L ** -n for L in Ls) / len(Ls) for n in range(NORD + 1)]
    c2 = sum((L * li(math.sqrt(x)) / (2 * math.sqrt(x))) ** 2 for x, L in zip(xs, Ls)) / len(Ls)
    return invL, c2, Ls[-1] - Ls[0]


prims = primitive_data(60)
co = {(p['q'], p['idx']): t_coeffs(p) for p in prims}
for k0, k1 in ((500, 600), (0, 500)):
    invL, c2, lam = window(k0, k1)
    cache = {}
    print(f"# window k = {k0}..{k1}, Lambda {lam:.4f}; columns: d P1_pi(first order, registered formula) P2_pi(orders 0..{NORD}) sigma")
    for d in range(3, 61):
        phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
        p1 = p2 = 0.0
        nreal = 0
        var = 0.0
        for row in characters(d):
            if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
                continue
            p = match_primitive(row, d, prims)
            c = co[(p['q'], p['idx'])]
            p1 += p['S'] + p['W'] * invL[1]
            p2 += sum(c[n] * invL[n] for n in range(NORD + 1))
            key = (p['q'], p['real'])
            if key not in cache:
                cache[key] = char_noise(p['q'], p['real'], lam)
            if p['real']:
                nreal += 1
                var += cache[key]
            else:
                var += 2 * cache[key]
        print(d, f"{(p1 + nreal * c2) / phi:.6f} {(p2 + nreal * c2) / phi:.6f} {math.sqrt(var) / phi:.6f}")
