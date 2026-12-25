#!/usr/bin/env python3
"""Referee of Theorem W (h108): shell count, exact lower bound (first inequality of (b)),
the two displayed second-inequality terms, and an adversarial test of Lemma 2' (slack 2)."""
import math, random, json
from sympy import divisors

def shell(Y, h, z, A):
    return [(x, n // x) for n in range(Y + 1, Y + h + 1) for x in divisors(n) if z < x <= A]

out = {}
for Y, h in [(10**6, 14), (10**8, 20), (10**10, 23)]:
    z = int(round(Y ** (1/3))); A = math.isqrt(Y + h)
    S = shell(Y, h, z, A); cols = sorted({x for x, y in S})
    Sset = set(S)
    bad = sum(1 for (x, y) in S if x > h and ((x, y+1) in Sset or (x, y-1) in Sset))
    L = lambda x: 8 * math.sqrt(2) * x ** 1.5 / math.sqrt(Y)
    first = 0.5 * sum(min(1, 1 / (L(x) + 1)) for x in cols if x > h)
    # displayed second inequality as written in h108 (b)
    t1 = 0.5 * sum(1 for x in cols if h < x <= Y ** (1/3) / 5)
    t2 = math.sqrt(Y) / (2 * (8 * math.sqrt(2) + 1)) * sum(x ** -1.5 for x in cols if x > max(h, Y ** (1/3) / 5))
    # corrected version: split at Y^(1/3): weight >= 1/(8sqrt2+1) below, 8sqrt2/((8sqrt2+1)L) above
    c = 8 * math.sqrt(2)
    t1c = 0.5 / (c + 1) * sum(1 for x in cols if h < x <= Y ** (1/3))
    t2c = 0.5 * c / (c + 1) * sum(1 / L(x) for x in cols if x > max(h, Y ** (1/3)))
    out[f'{Y}_{h}'] = dict(z=z, A=A, shell_points=len(S), columns=len(cols), two_point_columns=len(S) - len(cols),
                           neighbours_in_shell=bad, first_inequality=round(first, 3),
                           displayed_second=round(t1 + t2, 3), displayed_le_first=(t1 + t2 <= first + 1e-12),
                           corrected_second=round(t1c + t2c, 3), corrected_le_first=(t1c + t2c <= first + 1e-12),
                           h_over_37=round(h / 37, 3), h_ln_A_z=round(h * math.log(A / z), 2))

# Lemma 2' adversarial: lines with slack 2, measure support intervals and lengths vs 8 sqrt2 a^1.5/sqrtY
def support(Y, slope, icpt, z, A):
    xs = [x for x in range(z + 1, A + 1) if abs(Y / x - (slope * x + icpt)) <= 2]
    if not xs: return 0, 0.0, 0.0
    # components
    comps = []; start = xs[0]; prev = xs[0]
    for x in xs[1:]:
        if x != prev + 1: comps.append((start, prev)); start = x
        prev = x
    comps.append((start, prev))
    worst = max((b - a) / (8 * math.sqrt(2) * a ** 1.5 / math.sqrt(Y)) for a, b in comps)
    # weight per line in Theorem W's accounting: sum over integer x in support of min(1,1/(L(x)+1)); bound 2
    wt = sum(min(1, 1 / (8 * math.sqrt(2) * x ** 1.5 / math.sqrt(Y) + 1)) for x in xs)
    return len(comps), worst, wt

random.seed(1)
Y = 10**8; z = 464; A = 10000
res = {'max_components': 0, 'max_len_ratio': 0.0, 'max_weight': 0.0, 'n': 0}
for trial in range(1500):
    x0 = random.randint(z + 1, A)
    kind = trial % 3
    if kind == 0:   # tangent at x0 with shifted intercept
        slope = -Y / x0**2; icpt = Y / x0 - slope * x0 + random.uniform(-2, 2)
    elif kind == 1: # chord through two staircase points
        x1 = min(A, x0 + random.randint(1, max(1, int(8 * x0**1.5 / math.sqrt(Y)) + 1)))
        if x1 == x0: continue
        slope = (Y // x1 - Y // x0) / (x1 - x0); icpt = Y // x0 - slope * x0 + random.uniform(-1, 1)
    else:           # integer slope through a staircase point, shifted up to 2
        k = max(1, round(Y / x0**2)); slope = -k; icpt = Y // x0 + k * x0 + random.uniform(-2, 2)
    nc, wr, wt = support(Y, slope, icpt, z, A)
    res['n'] += 1
    res['max_components'] = max(res['max_components'], nc)
    res['max_len_ratio'] = max(res['max_len_ratio'], wr)
    res['max_weight'] = max(res['max_weight'], wt)
out['lemma2prime_adversarial_1e8'] = res
print(json.dumps(out, indent=1))
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH114/refW.json', 'w'))
