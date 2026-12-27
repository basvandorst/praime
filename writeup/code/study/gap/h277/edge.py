"""The d_min = 0 case: a residue exactly on a window edge."""
import sys, os, math, random, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from core import piece_params, residues, delta_exact, band_pieces
from fourier import partial, stable_H

Y, x0 = 10**8, 3200
l, D, M, W = piece_params(Y, x0); r = residues(Y, x0, l, D)
hits = [(t, v, ("r=0" if v==0 else "r=W" if v==W else "r=D-W" if v==D-W else "r=D-1" if v==D-1 else "?"))
        for t, v in enumerate(r) if v in (0, W, D-W, D-1)]
delta, sp, sm = delta_exact(r, D, W)
print("Y=1e8 x0=3200: l=%d D=%d M=%d W=%d  Delta=%d  |S|=%d" % (l, D, M, W, delta, sp+sm))
print("  residues exactly on a window edge:", hits)
print("  gcd(Y,x0) =", math.gcd(Y, x0), " x0 | Y:", Y % x0 == 0)
cum, _ = partial(r, l, D, W, 40000)
print("  |Delta_H - Delta| at H=1e3,1e4,4e4: %.6f %.6f %.6f" % (abs(cum[999]-delta), abs(cum[9999]-delta), abs(cum[-1]-delta)))
print("  -> converges to Delta -/+ %.4f : the truncated series takes the jump's MIDPOINT" % abs(cum[-1]-delta))

# how often does an edge hit happen? exact census over many pieces
rnd = random.Random(77731 + 1)
tot = 0; hit = 0; byscale = {}
for lab, Yb in (("1e8", 10**8), ("1e9", 10**9), ("1e10", 10**10)):
    n = h = 0
    for _ in range(40):
        Yv = rnd.randrange(Yb, 2*Yb)
        for xx in band_pieces(Yv, 12, 400)[:6]:
            ll, DD, MM, WW = piece_params(Yv, xx)
            rr = residues(Yv, xx, ll, DD)
            n += 1
            if any(v in (0, WW, DD-WW, DD-1) for v in rr): h += 1
    byscale[lab] = (h, n); tot += n; hit += h
print("  edge-hit census (exact):", byscale, " total %d/%d = %.4f" % (hit, tot, hit/tot))
json.dump(dict(hits=[(t, str(v), k) for t, v, k in hits], census=byscale), open("edge.json", "w"), indent=1)
