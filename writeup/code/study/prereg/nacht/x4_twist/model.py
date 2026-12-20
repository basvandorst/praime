import sys
from collections import defaultdict
from tp import *
from census import conditions

def qorbit(q, d, j):
    N = q ** d - 1
    x, e = j * q % N, 1
    while x != j:
        x, e = x * q % N, e + 1
    return e

def run(fn, maxe=None):
    obs = defaultdict(int); pr = defaultdict(float); cnt = defaultdict(int)
    for q, d, P, j, osz, even, vals in rows(fn):
        p, r = params(q)
        deg, h = hodge(q, d, j)
        e = qorbit(q, d, j)
        c = conditions(q, d, j)
        if c == 0:
            continue
        cnt[e] += 1
        pr[e] += 1 - (1 - q ** (-e)) ** c
        if not all(vals[x] == tp_p(x, h) for x in vertices(q, d, j)):
            obs[e] += 1
    return q, d, cnt, obs, pr

if __name__ == '__main__':
    for fn in sys.argv[1:]:
        q, d, cnt, obs, pr = run(fn)
        print(fn.split('/')[-1], ' '.join(f"e={e}:n={cnt[e]},obs={obs[e]},pred={pr[e]:.1f}" for e in sorted(cnt)))
