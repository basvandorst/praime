import sys, json, math
sys.dont_write_bytecode = True
from eng import *
D0, D1 = int(sys.argv[1]), int(sys.argv[2])
places = {}
def place(n):
    if n not in places:
        places[n] = Place(n)
    return places[n]
def orbit_key(ch, ords, n):
    best = None
    for b in range(1, n):
        if math.gcd(b, n) == 1:
            t = tuple((c * b) % o for c, o in zip(ch, ords))
            if best is None or t < best:
                best = t
    return best
for D in range(D0, D1 + 1):
    for M in range(1 << D, 2 << D):
        mod = Modulus(M)
        divs = sorted([c for c in range(2, 2 << D) if pmod(M, c) == 0], key=deg)
        seen = set()
        for ch in mod.characters():
            n, e = mod.exps(ch)
            if n == 1 or not mod.primitive(e):
                continue
            key = orbit_key(ch, mod.ords, n)
            if key in seen:
                continue
            seen.add(key)
            parts = []
            ss_all = True
            genus2 = 0
            for i in range(1, n):
                ni = n // math.gcd(n, i)
                ei = {r: (e[r] * i % n) // (n // ni) for r in mod.units}
                cond = next(c for c in divs if all(ei[r] == 0 for r in mod.units if pmod(r ^ 1, c) == 0))
                dc = deg(cond)
                genus2 += dc - 2
                if math.gcd(i, n) != i or dc <= 2:
                    continue
                cnt = [[0] * ni for _ in range(dc)]
                got = set()
                for r in mod.units:
                    rr = pmod(r, cond)
                    if rr not in got:
                        got.add(rr)
                        cnt[deg(rr)][ei[r]] += 1
                ls = lstar(cnt, ni)
                Pl = place(ni)
                for b in range(1, ni):
                    if math.gcd(b, ni) != 1:
                        continue
                    lsb = [[0] * ni for _ in ls]
                    for k, v in enumerate(ls):
                        for jj, x in enumerate(v):
                            lsb[k][jj * b % ni] += x
                    sl = np_char(lsb, Pl)
                    if any(s != Fraction(1, 2) for s in sl):
                        ss_all = False
                parts.append((i, ni, cond))
            print(json.dumps({'M': M, 'D': D, 'n': n, 'ch': ch, 'genus': genus2 // 2,
                              'cover_ss': ss_all, 'nontrivial_powers': [(i, ni, c) for i, ni, c in parts]}), flush=True)
