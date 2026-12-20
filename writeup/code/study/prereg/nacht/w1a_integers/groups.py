import math
from lfun import characters, primitive_data
from predict import match_primitive

prims = primitive_data(60)
for d in range(3, 61):
    phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
    groups = []
    seen = set()
    for row in characters(d):
        if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
            continue
        p = match_primitive(row, d, prims)
        if p['real']:
            groups.append((p['q'], 1, 1))
            continue
        key = tuple(round(v.real, 6) for v in row) + tuple(round(abs(v.imag), 6) for v in row)
        if key in seen:
            continue
        seen.add(key)
        groups.append((p['q'], 0, 2))
    print(d, phi, len(groups))
    for g in groups:
        print(*g)
