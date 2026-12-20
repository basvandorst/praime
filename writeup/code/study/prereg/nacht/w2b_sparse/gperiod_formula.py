import json, math
from tri_lib import small_irreducibles, order_t, pmod
from pyddf import pdiv, deriv, deg
IRR = small_irreducibles(14)
def factor_orders(h):
    out = set()
    for g in IRR:
        if deg(h) < 1: break
        if deg(g) > deg(h): break
        while deg(h) >= 1 and pmod(h, g) == 0:
            if g != 2: out.add(order_t(g))
            h = pdiv(h, g)
    if deg(h) >= 1: out.add(-1)
    return out
def lcm(xs):
    r = 1
    for x in xs: r = r * x // math.gcd(r, x)
    return r
def formula_m(gkey):
    ex = list(map(int, gkey.split()))
    g = 0
    for e in ex: g ^= 1 << e
    gp = deriv(g)
    he = gp << 1
    ho = (gp << 1) ^ g
    oe = factor_orders(he) if he else set()
    oo = factor_orders(ho)
    return oe, oo
if __name__ == '__main__':
    d = json.load(open('fixedg_periods2.json'))
    ok = bad = 0
    for k, v in sorted(d.items(), key=lambda kv: (kv[1]['P'] or 10**9)):
        P = v['P']
        oe, oo = formula_m(k)
        L = lcm([x for x in oe | oo if x > 0])
        if P is None:
            print(k, 'P None', 'orders even', sorted(oe), 'odd', sorted(oo), 'L', L)
            continue
        m = P
        while m % 2 == 0: m //= 2
        good = L % m == 0
        ok += good; bad += not good
        if not good or P > 56: print(k, 'P', P, 'm', m, 'orders even', sorted(oe), 'odd', sorted(oo), 'L', L, 'OK' if good else 'FAIL')
    print('m | L for', ok, 'of', ok + bad)
