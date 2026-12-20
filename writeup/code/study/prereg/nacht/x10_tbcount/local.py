import sys
from collections import Counter, defaultdict
from f2 import *
from crit import mm
from nonsq import factor, ram, crit_on


def minpoly_mod(y, p):
    n = p.bit_length() - 1
    rows = []
    cur = 1
    for k in range(n + 1):
        v, comb = cur, 1 << k
        for pv, pc in rows:
            if v ^ pv < v:
                v ^= pv
                comb ^= pc
        if v == 0:
            return comb
        rows.append((v, comb))
        rows.sort(key=lambda r: -r[0])
        cur = mm(cur, y, p)
    return None


def groups(L):
    A = sqrt2(deriv2(L))
    g = defaultdict(lambda: [1, []])
    for p, m in factor(A):
        pi = minpoly_mod(pmod2(L, p), p)
        if m == 1:
            g[pi][0] = clmul(g[pi][0], p)
        else:
            g[pi][1].append((m, ram(L, p), p))
    return g


def main():
    stat = defaultdict(Counter)
    for d in [int(x) for x in sys.argv[1].split(',')]:
        tb = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
        for low in range(0, 1 << d, 2):
            L = low | (1 << d)
            g = groups(L)
            known_bad = False
            unknown = []
            for pi, (As, mult) in g.items():
                wm = [(m, e) for m, e, p in mult if e % 2 == 0]
                if not wm:
                    if not crit_on(L, As):
                        known_bad = True
                    continue
                unknown.append((tuple(sorted(wm)), crit_on(L, As), As == 1 or crit_on(L, As) and all(ram(L, q) % 2 for q, mm_ in factor(As))))
            if known_bad or not unknown:
                continue
            if len(unknown) == 1:
                stat[unknown[0]][L in tb] += 1
            else:
                stat[('multi',)][L in tb] += 1
    for k in sorted(stat, key=str):
        print(k, dict(stat[k]))


if __name__ == '__main__':
    main()
