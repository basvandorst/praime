import sys, json
sys.dont_write_bytecode = True
from eng import *
D0, D1 = int(sys.argv[1]), int(sys.argv[2])
num = len(sys.argv) > 3 and sys.argv[3] == 'num'
places = {}
for D in range(D0, D1 + 1):
    for M in range(1 << D, 2 << D):
        mod = Modulus(M)
        for ch in mod.characters():
            n, e = mod.exps(ch)
            if n == 1 or not mod.primitive(e):
                continue
            ls = lstar(mod.lpoly(n, e), n)
            if n not in places:
                places[n] = Place(n)
            sl = np_char(ls, places[n])
            rec = {'M': M, 'D': D, 'fac': {str(k): v for k, v in mod.fac.items()}, 'n': n, 'ch': ch,
                   'slopes': [str(s) for s in sl], 'deg': len(ls) - 1}
            if num:
                rec['tors'] = numeric_torsion(ls, n)
            print(json.dumps(rec), flush=True)
