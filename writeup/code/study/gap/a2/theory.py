"""theory.py a b : data-free predictions for a cell (closed forms only; no prime of the cell)."""
import sys, math, json
import numpy as np, lib
a, b = int(float(sys.argv[1])), int(float(sys.argv[2]))
x = (a + b) / 2
zs = [2, 3, 5, 7, 13, 31, 97, 199, 499, 997, int(x ** (1 / 2.5)), int(x ** (1 / 2.2))]
zs = sorted(set(zs))
pr = lib.small_primes(200000)
out = {'cell': [a, b], 'curve': {}, 'gprev_formula': {}}
print('cell', a, b, 'ln x', round(math.log(x), 4), 'Cramer entropy log2(e ln x)', round(math.log2(math.e * math.log(x)), 4))
print('     z      u  s_closed  s_roughcount  R_pred=h(s)/s')
for z in zs:
    s = lib.s_model(a, b, z)
    se = lib.s_of(a, b, z)[0] if '--exact' in sys.argv else float('nan')
    out['curve'][z] = dict(u=math.log(x) / math.log(z), s=s, R_pred=lib.geom_entropy(s))
    print('%6d %6.3f %9.5f %9.5f %9.4f' % (z, math.log(x) / math.log(z), s, se, lib.geom_entropy(s)))
print('previous-gap information beyond level z, formula sum_{l>z} 1/(2 ln2 (1-s_z) l^3):')
for z in (3, 7, 31, 199):
    S = float(np.sum(1.0 / pr[pr > z].astype(float) ** 3))
    v = S / (2 * math.log(2) * (1 - lib.s_model(a, b, z)))
    out['gprev_formula'][z] = v
    print('   z=%d  sum 1/l^3 = %.6g   bits = %.6f' % (z, S, v))
print('zeros: density modulation variance 2*50/x -> bits', 100 / x / (2 * math.log(2)))
json.dump(out, open('theory_%d.json' % a, 'w'), indent=1)
