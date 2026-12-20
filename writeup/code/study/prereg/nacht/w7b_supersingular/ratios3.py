import sys, json, math, cmath
sys.dont_write_bytecode = True
from eng import *
mods_list = [int(x) for x in open(sys.argv[1]).read().split()]
for M in mods_list:
    if True:
        D = deg(M)
        if not irreducible(M):
            continue
        mod = Modulus(M)
        for ch in mod.characters():
            n, e = mod.exps(ch)
            if n == 1:
                continue
            ls = lstar(mod.lpoly(n, e), n)
            c = [to_complex(v, n) for v in ls]
            al = [1 / z for z in roots(c)]
            pairs = []
            for i in range(len(al)):
                for k in range(i + 1, len(al)):
                    o = torsion_order(al[i] / al[k], 4000, 1e-8)
                    if o:
                        pairs.append(o)
            print(json.dumps({'M': M, 'D': D, 'n': n, 'ch': ch, 'nzeros': len(al), 'torsion_pairs': pairs}), flush=True)
