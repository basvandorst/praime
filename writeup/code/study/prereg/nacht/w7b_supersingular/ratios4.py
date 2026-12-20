import sys, json, math, cmath
sys.dont_write_bytecode = True
from fractions import Fraction
from eng import *
def orbit_key(ch, ords, n):
    best = None
    for b in range(1, n):
        if math.gcd(b, n) == 1:
            t = tuple((c * b) % o for c, o in zip(ch, ords))
            if best is None or t < best:
                best = t
    return best
def tors(w):
    a = (cmath.phase(w) / (2 * math.pi)) % 1.0
    fr = Fraction(a).limit_denominator(4000)
    if abs(a - float(fr)) < 1e-9:
        return fr.denominator
    return 0
d = int(sys.argv[1])
for M in range(1 << d, 2 << d):
    if not irreducible(M):
        continue
    mod = Modulus(M)
    seen = set()
    for ch in mod.characters():
        n, e = mod.exps(ch)
        if n == 1:
            continue
        k = orbit_key(ch, mod.ords, n)
        if k in seen:
            continue
        seen.add(k)
        ls = lstar(mod.lpoly(n, e), n)
        al = [1 / z for z in roots([to_complex(v, n) for v in ls])]
        pairs = [torsion_order(al[i] / al[j], 4000, 1e-8) for i in range(len(al)) for j in range(i + 1, len(al))]
        pairs = [p for p in pairs if p]
        print(json.dumps({'M': M, 'D': d, 'n': n, 'ch': ch, 'nzeros': len(al), 'torsion_pairs': pairs}), flush=True)
