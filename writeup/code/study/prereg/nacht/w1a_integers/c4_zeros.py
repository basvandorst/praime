import json
import math
from lfun import primitive_data
from zeros import hardy

TMAX, STEP = 1.0, 0.004


def low_zeros(p):
    ts = [i * STEP - TMAX for i in range(int(2 * TMAX / STEP) + 1)]
    re, _ = hardy(p['row'], p['q'], p['parity'], ts)
    out = []
    for i in range(len(ts) - 1):
        if re[i] * re[i + 1] < 0:
            out.append(ts[i] - re[i] * (ts[i + 1] - ts[i]) / (re[i + 1] - re[i]))
    return out


res = {}
for p in primitive_data(60):
    if p['W'] < 0.5:
        continue
    res[f"{p['q']}_{p['idx']}"] = low_zeros(p)
json.dump(res, open('c4_zeros.json', 'w'))
print(len(res), sum(len(v) for v in res.values()))
