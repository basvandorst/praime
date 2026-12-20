import sys
from math import gcd
sys.path.insert(0, '/home/bas/tien-experimenten/ronde5/hd/c_char3')
from analyse import report, lift_k, neg_in


def ordm(q, m):
    x, o = q % m, 1
    while x != 1 % m:
        x, o = x * q % m, o + 1
    return o


def phi(m):
    return sum(1 for a in range(1, m + 1) if gcd(a, m) == 1)


def run(q, degrees):
    p = q
    for e in degrees:
        print(f'\n===== q={q} e={e}')
        rows, pairs, zeros = report(q, e)
        lift_chars = lift_pair = 0
        nonlift_bad_index = []
        d2_viol = []
        full = []
        for (m, par, cls, chars, withpair, rat, dbl, chdbl, zrat, dens, bound, viol) in rows:
            k = lift_k(q, e, m)
            idx = phi(m) // ordm(q, m)
            if k:
                lift_chars += chars
                lift_pair += withpair
                b2 = (2 * p // gcd(2, p)) * m * (e // k)
                bad = [d for d in dens if b2 % d]
                if bad:
                    d2_viol.append((m, bad))
            elif rat:
                nonlift_bad_index.append((m, idx, withpair, sorted(dens)))
            if chars and withpair == chars:
                full.append(m)
        frac = lift_pair / lift_chars if lift_chars else 0
        print(f'lift chars {lift_chars}, with pair {lift_pair} ({100 * frac:.1f}%)')
        print(f'non-lift classes with pairs (m, index, chars, dens): {nonlift_bad_index}')
        print(f'D2 violations (lcm(2,p) m e/k): {d2_viol}')
        print(f'classes where every character has a pair: {full}')


if __name__ == '__main__':
    q = int(sys.argv[1])
    run(q, list(map(int, sys.argv[2:])))
