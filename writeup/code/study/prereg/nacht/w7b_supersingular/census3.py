import sys, json
sys.dont_write_bytecode = True
from eng import *
mods_list = [int(x) for x in open(sys.argv[1]).read().split()]
num = len(sys.argv) > 2 and sys.argv[2] == 'num'
places = {}
def place(n):
    if n not in places:
        places[n] = Place(n)
    return places[n]
for M in mods_list:
    if True:
        D = deg(M)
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
