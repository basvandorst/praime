import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from tp import *
from census import conditions
from model import qorbit

qo = lru_cache(None)(qorbit)

def orbit_rep(q, d, j):
    p, r = params(q)
    N = q ** d - 1
    x, m = j, j
    for _ in range(r * d):
        x = x * p % N
        m = min(m, x)
    return m

@lru_cache(None)
def analyze(r, deg, h, vals):
    npv = newton_vals(list(vals))
    T = [tp_p(x, h) for x in range(deg + 1)]
    x1 = any(a < b for a, b in zip(npv, T))
    isq = all(a == b for a, b in zip(npv, T))
    vok = all(vals[x] == T[x] for x in sorted(set(a for a in h if 0 < a < deg)))
    sl = [(npv[m] - npv[m - 1]) / r for m in range(1, deg + 1)]
    attained = sl.count(0) == min(h) and sl.count(1) == deg - max(h)
    x6 = r == 3 and attained and any(0 < s < 1 and not (F(1, 3) <= s <= F(2, 3)) for s in sl)
    return int(x1), int(vok != isq), int(isq), int(attained), int(npv[deg] != T[deg]), int(x6), int(r == 3 and attained and not isq)

for fn in sys.argv[1:]:
    n = 0
    bad = defaultdict(int)
    eq = att = 0
    fails = defaultdict(set); seen = defaultdict(set)
    pred1 = 0.0; obs1 = 0; ngen = 0; fgen = 0; interior = 0; Ps = set()
    q = d = None
    for q, d, P, j, osz, even, vals in rows(fn):
        p, r = params(q)
        N = q ** d - 1
        deg, h = hodge(q, d, j)
        Ps.add(P)
        x1, x2, isq, attained, x5, x6, intr = analyze(r, deg, h, tuple(vals))
        n += 1
        bad['X1'] += x1
        bad['X2'] += x2
        eq += isq
        att += attained
        if r <= 2:
            bad['X3'] += attained != isq
        bad['X5'] += x5
        bad['X6'] += x6
        interior += intr
        seen[P].add(j)
        if not isq:
            fails[P].add(j)
        e = qo(q, d, j)
        if e == 1:
            c = conditions(q, d, j)
            pred1 += 1 - (1 - 1 / q) ** c
            obs1 += not isq
        if e == d:
            ngen += 1
            fgen += not isq
    for P in fails:
        for j in fails[P]:
            jd = orbit_rep(q, d, (q ** d - 1) - j)
            if jd not in fails[P] and jd in seen[P]:
                bad['X7'] += 1
    bad = {k: v for k, v in bad.items() if v}
    print(f"== {fn}: q={q} d={d} P={len(Ps)} pairs={n} NP==TP {eq} ({100*eq/n:.3f}%) attained {att} | violations {dict(bad)}")
    print(f"   D1 e=1: obs {obs1} pred1 {pred1:.1f} ratio {obs1/pred1 if pred1 else float('nan'):.3f} | D2 generic: {fgen}/{ngen} ({100*fgen/max(ngen,1):.3f}%) | D4 interior-vertex failures (r=3, attained, NP!=TP): {interior}")
