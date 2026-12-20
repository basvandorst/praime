import sys, json
sys.dont_write_bytecode = True
from math import comb
def sk_good(j):
    x = 2 % j
    for _ in range(2 * j):
        if x == j - 1:
            return True
        x = x * 2 % j
    return j == 1
def reduce_poly(coeffs):
    c = dict(coeffs)
    changed = True
    while changed:
        changed = False
        for e in sorted([e for e, v in c.items() if v and e > 0 and e % 2 == 0], reverse=True):
            c[e] = 0
            c[e // 2] = c.get(e // 2, 0) ^ 1
            changed = True
    return frozenset(e for e, v in c.items() if v and e % 2 == 1)
def translate(j):
    return reduce_poly({e: comb(j, e) % 2 for e in range(j + 1)})
def two_pow_plus_one(e):
    return e == 1 or (e > 2 and (e - 1) & (e - 2) == 0)
def predict(j, exps):
    exps = frozenset(exps)
    if not sk_good(j):
        return False
    if two_pow_plus_one(j):
        return all(two_pow_plus_one(e) for e in exps)
    free = {1, 3}
    for base in (frozenset([j]), translate(j)):
        if all(e in free for e in exps ^ base):
            return True
    return False
if __name__ == '__main__':
    tot = ok = 0
    for f in sys.argv[1:]:
        for l in open(f):
            r = json.loads(l)
            ss = all(s == '1/2' for s in r['slopes'])
            tot += 1
            ok += ss == predict(r['j'], r['f_exponents'])
    print('curves', tot, 'rule correct', ok)
    for j in (17, 19, 21, 23):
        print(j, 'SK-good', sk_good(j), 'translate', sorted(translate(j)))
