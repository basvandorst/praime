import sys, cmath, json
from math import gcd, pi
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x20_consecutive/src')
import los

def order(g, m):
    k, x = 1, g % m
    while x != 1 % m:
        x = x * g % m; k += 1
    return k

def characters(m):
    if m == 1:
        return [[1.0]]
    units = [a for a in range(1, m) if gcd(a, m) == 1]
    n = len(units)
    gen = next((g for g in units if order(g, m) == n), None)
    gens = [gen] if gen else [m - 1, 5]
    ords = [order(g, m) for g in gens]
    rep = {}
    def build(i, val, ex):
        if i == len(gens):
            rep[val] = tuple(ex); return
        x = val
        for e in range(ords[i]):
            build(i + 1, x, ex + [e]); x = x * gens[i] % m
    build(0, 1, [])
    assert len(rep) == n
    out = []
    def choose(i, js):
        if i == len(gens):
            v = [0j] * m
            for a, ex in rep.items():
                v[a] = cmath.exp(2j * pi * sum(js[k] * ex[k] / ords[k] for k in range(len(gens))))
            out.append(v); return
        for j in range(ords[i]): choose(i + 1, js + [j])
    choose(0, [])
    return out

los.characters = characters

if __name__ == "__main__":
    out = {}
    for q in (3, 4, 5, 7, 8, 9, 10, 11, 12, 16):
        c1, c2, S = los.constants(q)
        out[str(q)] = {"c1": {f"{a},{b}": v for (a, b), v in c1.items()}, "c2": {f"{a},{b}": v for (a, b), v in c2.items()}, "S0c": {str(k): v for k, v in S.items()}}
    json.dump(out, open('/home/bas/tien-experimenten/nacht/x24_consec_theory/out/los_constants_fixed.json', 'w'), indent=1)
    old = json.load(open('/home/bas/tien-experimenten/nacht/x21_consec2/data/los_constants.json'))
    old.update(json.load(open('/home/bas/tien-experimenten/nacht/x21_consec2/data/los_constants_new.json')))
    for q in out:
        if q not in old: continue
        dmax = max(abs(out[q]['c2'][k] - old[q]['c2'][k]) for k in out[q]['c2'])
        print(q, "max |c2_fixed - c2_X20/X21| =", f"{dmax:.4f}")
