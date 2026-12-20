import sys, json, math, cmath
sys.dont_write_bytecode = True
from eng import *
D0, D1 = int(sys.argv[1]), int(sys.argv[2])
for D in range(D0, D1 + 1):
    for M in range(1 << D, 2 << D):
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
