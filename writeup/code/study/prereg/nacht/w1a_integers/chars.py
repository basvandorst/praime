import json
import math
from lfun import characters, is_primitive, primitive_data


def char_series(rows, kmax):
    prims = primitive_data(60)
    out = []
    for p in prims:
        q = p['q']
        co = [r for r in range(q) if math.gcd(r, q) == 1]
        ser = []
        for rec in rows[:kmax + 1]:
            dev = rec['devth'][str(q)]
            z = sum(p['row'][r] * v for r, v in zip(co, dev))
            ser.append(z)
        out.append(dict(q=q, idx=p['idx'], real=p['real'], parity=p['parity'], S=p['S'], W=p['W'], r1=p['r1'], L1=abs(p['L1']), ser=ser))
    return out
