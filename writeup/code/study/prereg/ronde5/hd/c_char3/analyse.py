import sys
from collections import defaultdict, Counter
from math import gcd

DIR = '/home/bas/tien-experimenten/ronde5/hd/c_char3/'


def neg_in(q, m):
    if m <= 2:
        return True
    x, seen = q % m, set()
    while x not in seen:
        seen.add(x)
        x = x * q % m
    return (m - 1) in seen


def lift_k(q, e, m):
    ks = [k for k in range(1, e) if e % k == 0 and (q ** k - 1) % m == 0]
    return min(ks) if ks else None


def restriction_order(q, e, m):
    n = q ** e - 1
    sub = n // (q - 1)
    return m // gcd(m, sub)


def load(q, e):
    table = {}
    head = []
    with open(f'{DIR}out{q}_{e}.txt') as fh:
        for line in fh:
            if line.startswith('#'):
                head.append(line.rstrip())
                continue
            v = list(map(int, line.split()))
            table[v[0]] = v[1:]
    pairs = defaultdict(list)
    zeros = defaultdict(list)
    with open(f'{DIR}rat{q}_{e}.txt') as fh:
        for line in fh:
            w = line.split()
            p, j, m = int(w[3]), int(w[4]), int(w[5])
            num, den = map(int, w[6].split('/'))
            if w[0] == 'R':
                pairs[m].append((p, j, num, den))
            else:
                zeros[m].append((p, j, num, den))
    return head, table, pairs, zeros


def report(q, e):
    head, table, pairs, zeros = load(q, e)
    print('\n'.join(head))
    print(f'{"m":>5} {"par":>3} {"cls":>4} {"chars":>8} {"w/pair":>7} {"rat":>6} {"dbl":>5} {"zrat":>5}  denominators  [C3 bound]')
    out = []
    for m in sorted(table):
        chars, withpair, npairs, rat, dbl, chdbl, zrat = table[m]
        r = restriction_order(q, e, m)
        par = 'E' if r == 1 else ('O' if q == 3 else f'r{r}')
        k = lift_k(q, e, m)
        cls = f'L{k}' if k else ('X' if neg_in(q, m) else '-')
        dens = Counter(d for (_, _, _, d) in pairs[m])
        bound = 2 * m * (e // k) if k else None
        viol = [d for d in dens if bound and bound % d]
        flag = ''
        if k and viol:
            flag = f' C3-VIOL {sorted(viol)}'
        if not k and not neg_in(q, m) and rat:
            flag = ' SUPPORT-VIOL'
        if chars and withpair == chars:
            flag += ' ALL'
        ds = ' '.join(f'{d}:{c}' for d, c in sorted(dens.items()))
        print(f'{m:>5} {par:>3} {cls:>4} {chars:>8} {withpair:>7} {rat:>6} {dbl:>5} {zrat:>5}  {ds} [{bound}]{flag}')
        out.append((m, par, cls, chars, withpair, rat, dbl, chdbl, zrat, dict(dens), bound, viol))
    return out, pairs, zeros


if __name__ == '__main__':
    q = int(sys.argv[1])
    for e in map(int, sys.argv[2:]):
        print(f'\n===== q={q} e={e}')
        report(q, e)
