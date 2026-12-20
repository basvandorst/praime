import sys, json
sys.dont_write_bytecode = True
from eng import *
D0, D1 = int(sys.argv[1]), int(sys.argv[2])
num = len(sys.argv) > 3 and sys.argv[3] == 'num'
places = {}
def place(n):
    if n not in places:
        places[n] = Place(n)
    return places[n]
def comp_lstar(mod, e, n, m1):
    rest = mod.M
    q, r = 0, rest
    m2 = None
    for R in mod.units:
        pass
    lift = {}
    for R in mod.units:
        if m2 is None:
            break
    return None
for D in range(D0, D1 + 1):
    for M in range(1 << D, 2 << D):
        mod = Modulus(M)
        comps = [c[2] for c in mod.comps]
        cofac = []
        for i, pm in enumerate(comps):
            other = 1
            for j, c in enumerate(comps):
                if j != i:
                    other = pmul(other, c)
            cofac.append(other)
        for ch in mod.characters():
            n, e = mod.exps(ch)
            if n == 1 or not mod.primitive(e):
                continue
            ls = lstar(mod.lpoly(n, e), n)
            P = place(n)
            sl = np_char(ls, P)
            rec = {'M': M, 'D': D, 'fac': {str(k): v for k, v in mod.fac.items()}, 'n': n, 'ch': ch,
                   'slopes': [str(s) for s in sl]}
            if len(comps) > 1:
                glued = []
                for pm, other in zip(comps, cofac):
                    dp = deg(pm)
                    cnt = [[0] * n for _ in range(dp)]
                    for R in mod.units:
                        if pmod(R ^ 1, other) == 0:
                            cnt[deg(pmod(R, pm))][e[R]] += 1
                    lsc = lstar(cnt, n)
                    glued += np_char(lsc, P)
                glued += [Fraction(0), Fraction(1)] * (len(comps) - 1)
                rec['glued'] = [str(s) for s in sorted(glued)]
            if num:
                rec['tors'] = numeric_torsion(ls, n)
            print(json.dumps(rec), flush=True)
