"""Window dependence of the integer-radius average.  For several R: 100 integer radii R..R+99 and
100 random real radii in the same range; the hull total r^(-2/3) f0 (exact), and the model edge
counts (exact for the disc, checked in exact_check.py; the point-on-circle case phi = 0 = theta_0 is
set to 0) by direction class for t in [20, 160]:
  pyth: |v| integer; near: min(|q|,|p'|) <= 3; slow: ||k1 t + k2 N/t|| < 1e-3 for some |k| <= 2,
  k2 != 0 (phase pair nearly frozen along the direction k over the window); generic: the rest."""
import sys, math, json, random
import numpy as np
from math import isqrt, gcd
sys.path.insert(0, '.')
from hull_dirs import analyse
from phases import model_E

TLO, THI = 20, 160
rows = []
for q in range(-THI-1, THI+2):
    for p in range(-THI-1, THI+2):
        n = q*q + p*p
        if n < TLO*TLO or n > THI*THI or gcd(abs(q), abs(p)) != 1: continue
        N = (q * pow(p % n, -1, n)) % n
        rows.append((q, p, n, N))
rows = np.array(rows, dtype=np.int64)
q, p, n, N = rows.T
t = np.sqrt(n.astype(float)); s = N/n
pyth = np.abs(t - np.round(t)) < 1e-9
near = (np.minimum(np.abs(q), np.abs(p)) <= 3) & ~pyth
def nrm(x): return np.abs(x - np.round(x))
slow = np.zeros(len(t), bool)
for k1 in range(-2, 3):
    for k2 in range(-2, 3):
        if k2 == 0: continue
        slow |= nrm(k1*t + k2*N/t) < 1e-3
slow &= ~pyth & ~near
gen = ~pyth & ~near & ~slow
classes = dict(pyth=pyth, near=near, slow=slow, generic=gen)

def run(R, kind, nrad, seed=3):
    rng = random.Random(seed)
    tot = []; cls = {k: 0.0 for k in classes}
    for j in range(nrad):
        if kind == 'int':
            r = R + j; S = 16*r*r
        else:
            S = rng.randrange(16*R*R, 16*(R+nrad)**2); r = math.sqrt(S)/4
        f0, _ = analyse(S)
        tot.append(f0 / r**(2/3))
        G = r*t; m0 = np.floor(G).astype(np.int64); phi = G - m0
        th = ((m0 % n) * N % n) / n
        lam = t**3/r
        E = model_E(lam, s, phi, th).astype(bool)
        E &= ~((phi == 0) & (th == 0))
        for k, m in classes.items():
            cls[k] += (E & m).sum() / r**(2/3)
    m = sum(tot)/nrad; sd = math.sqrt(sum((x-m)**2 for x in tot)/(nrad-1))
    return dict(mean=m, se=sd/math.sqrt(nrad), **{k: v/nrad for k, v in cls.items()})

if __name__ == '__main__':
    out = {}
    Rs = [int(x) for x in sys.argv[1:]] or [10000, 15000, 30000, 40000]
    print("R      kind  mean    se     | class means x R^(-2/3): pyth  near  slow  generic")
    for R in Rs:
        for kind in ('int', 'rnd'):
            res = run(R, kind, 100)
            out['%d_%s' % (R, kind)] = res
            print("%6d %4s %.4f %.4f | %.4f %.4f %.4f %.4f" % (R, kind, res['mean'], res['se'],
                  res['pyth'], res['near'], res['slow'], res['generic']))
    with open('window_scan.json', 'w') as fh:
        json.dump(out, fh, indent=1)
