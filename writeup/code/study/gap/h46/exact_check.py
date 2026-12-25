"""Direction-by-direction test of the lattice-line model against the real hull, at integer and at
random real radii.  For each radius: the set of primitive outward normals v of the hull edges
(from the upper chain, mirrored, plus the two vertical edges), against the model indicator
E_v = E(lambda_v, s_v; {r t}, {m_0 N_v / n}) evaluated for every primitive v with t in [TLO, THI].
Reports mismatches by class (Pythagorean, near-axis min(|q|,|p'|) <= 3, Pell-frozen
||k1 t + k2 N/t|| < 1e-3 for some |k| <= 2, generic) and the per-class edge counts (hull) for the
two kinds of radii.  Also lists, for the first integer radius, the hull edges with t > 50."""
import sys, math, json, random
import numpy as np
from math import isqrt, gcd
sys.path.insert(0, '.')
from hull_dirs import upper_hull
from phases import model_E

R = int(sys.argv[1]); nrad = int(sys.argv[2]); TLO = float(sys.argv[3]); THI = float(sys.argv[4])

# directions
rows = []
T2 = int(THI) + 1
for q in range(-T2, T2+1):
    for p in range(-T2, T2+1):
        n = q*q + p*p
        if n < TLO*TLO or n > THI*THI or gcd(abs(q), abs(p)) != 1: continue
        N = (q * pow(p % n, -1, n)) % n
        rows.append((q, p, n, N))
rows = np.array(rows, dtype=np.int64)
q, p, n, N = rows.T
t = np.sqrt(n.astype(float)); s = N/n
key = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(q, p))}
pyth = np.abs(t - np.round(t)) < 1e-9
near = (np.minimum(np.abs(q), np.abs(p)) <= 3) & ~pyth
def nrm(x): return np.abs(x - np.round(x))
pell = np.zeros(len(t), bool)
for k1 in range(-2, 3):
    for k2 in range(-2, 3):
        if k2 == 0: continue
        pell |= nrm(k1*t + k2*N/t) < 1e-3
pell &= ~pyth & ~near
gen = ~pyth & ~near & ~pell
classes = dict(pyth=pyth, near=near, pell=pell, generic=gen)
print("directions", len(t), {k: int(v.sum()) for k, v in classes.items()})

def hull_normals(S):
    """outward normals v = (dy, -dx)/g of the edges, as (q, p') pairs with v = (p', -q) convention:
    PROOF.md: v = (p', -q), w = (q, p').  Edge direction w = (dx, dy)/g, so (q, p') = (dx, dy)/g."""
    xmax = isqrt(S) // 4
    up = [(x, isqrt(S - 16*x*x) // 4) for x in range(-xmax, xmax+1)]
    U = upper_hull(up)
    shared = 1 if up[-1][1] == 0 else 0
    out = []
    for a, b in zip(U, U[1:]):
        dx = b[0]-a[0]; dy = b[1]-a[1]; g = gcd(dx, abs(dy))
        out.append((dx//g, dy//g)); out.append((-dx//g, -dy//g))    # mirrored edge (lower chain)
    if not shared:
        out.append((0, 1)); out.append((0, -1))
    return out

rng = random.Random(5)
summary = {}
for kind in ('int', 'rnd'):
    mism = {k: [0, 0] for k in classes}      # [hull edge but model 0, model 1 but no hull edge]
    hullcnt = {k: 0 for k in classes}; modelcnt = {k: 0 for k in classes}
    for j in range(nrad):
        if kind == 'int':
            r = R + j; S = 16*r*r
        else:
            S = rng.randrange(16*R*R, 16*(R+nrad)**2); r = math.sqrt(S)/4
        G = r*t; m0 = np.floor(G).astype(np.int64); phi = G - m0
        th = ((m0 % n) * N % n) / n
        lam = t**3/r
        E = model_E(lam, s, phi, th).astype(bool)
        hv = np.zeros(len(t), bool)
        big = []
        for (a, b) in hull_normals(S):
            i = key.get((a, b))
            if i is not None:
                hv[i] = True
            tt = math.sqrt(a*a+b*b)
            if tt > 50 and kind == 'int' and j == 0: big.append((a, b, round(tt, 1)))
        if kind == 'int' and j == 0:
            print("hull edges with t > 50 at r =", r, ":", sorted(big, key=lambda x: x[2]))
        for k, m in classes.items():
            mism[k][0] += int((hv & ~E & m).sum()); mism[k][1] += int((~hv & E & m).sum())
            hullcnt[k] += int((hv & m).sum()); modelcnt[k] += int((E & m).sum())
    summary[kind] = dict(mismatch=mism, hull=hullcnt, model=modelcnt)
    print(kind, "per radius: hull", {k: round(v/nrad, 2) for k, v in hullcnt.items()},
          "model", {k: round(v/nrad, 2) for k, v in modelcnt.items()},
          "mismatches(total over radii) [hull&!model, model&!hull]", mism)
with open('exact_check_%d_%g_%g.json' % (R, TLO, THI), 'w') as fh:
    json.dump(summary, fh)
