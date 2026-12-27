"""Held-out: one random Y near 1e10, own seed, after the verdict was hashed."""
import sys, os, json, math, random, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from core import piece_params, residues, delta_exact, band_pieces
from fourier import partial, stable_H, c_terms

rnd = random.Random(77731)
_ = rnd.randrange(10**8, 10**9)           # consume the main batch's draw
Y = rnd.randrange(10**10, 2*10**10)
print("held-out Y =", Y, " (x0 | Y for any band x0:",
      any(Y % x == 0 for x in band_pieces(Y, 12, 120)), ")")
HCAP = 40000; rows = []
for x0 in band_pieces(Y, 12, 120):
    l, D, M, W = piece_params(Y, x0)
    r = residues(Y, x0, l, D)
    delta, sp, sm = delta_exact(r, D, W)
    cum, safe = partial(r, l, D, W, HCAP)
    Hs = stable_H(cum, delta, HCAP)
    hs = np.arange(1, HCAP+1); Sw = c_terms(hs, D, W)
    dm = min(min(abs(v-W), abs(v-(D-W)), v, abs(D-1-v)) for v in r)
    l1s = (float(np.sum(np.sqrt((2*Sw[:Hs])**2+1.0)/D))*2 + 1.0/D) if Hs else None
    rows.append(dict(x0=x0, l=l, D=D, M=M, W=W, delta=delta, S=sp+sm, Hstar=Hs,
                     dmin=dm, exact_int=bool(safe), final_err=float(abs(cum[-1]-delta)),
                     l1_star=l1s, targets=(W+1)/l,
                     ratio_l=(Hs/l if Hs else None),
                     ratio_lnD=(Hs/(l*math.log(D)) if Hs else None),
                     pred=(D/(math.pi*dm) if dm > 0 else None)))
ok = [r for r in rows if r["Hstar"]]
print("n = %d, with H* = %d, exact int64 = %s" % (len(rows), len(ok), all(r["exact_int"] for r in rows)))
print("H1 median H*/l          = %.4f   [registered 0.4-2.0]" % st.median([r["ratio_l"] for r in ok]))
print("H2 median H*/(l lnD)    = %.4f   [registered < 0.1]" % st.median([r["ratio_lnD"] for r in ok]))
print("H3 corr(log H*, log D/(pi dmin)) = %.4f   [registered > 0.7]"
      % float(np.corrcoef(np.log([r["Hstar"] for r in ok]), np.log([r["pred"] for r in ok]))[0,1]))
print("H4 median sum|c_h|      = %.4f   [registered < 5]" % st.median([r["l1_star"] for r in ok]))
print("H5 min (W+1)/l          = %.3e  [registered >= 1e4]" % min(r["targets"] for r in rows))
print("H6 edge hits (dmin=0)   = %d     [registered 0]" % sum(1 for r in rows if r["dmin"] == 0))
print("   median H*/|S| = %.3f   median l = %.1f  median |S| = %.1f  max final_err = %.3e"
      % (st.median([r["Hstar"]/r["S"] for r in ok if r["S"]]), st.median([r["l"] for r in rows]),
         st.median([r["S"] for r in rows]), max(r["final_err"] for r in rows)))
json.dump(dict(Y=Y, rows=rows), open("heldout.json", "w"), indent=1)
