"""Route 1 main batch: H* (stable) against l and ln D."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, math, random, numpy as np
from core import piece_params, residues, delta_exact, band_pieces
from fourier import partial, stable_H, c_terms

HCAP = 40000
rnd = random.Random(77731)
Yrand = rnd.randrange(10**8, 10**9)
scales = [("1e8", 10**8), ("1e9", 10**9), ("randY", Yrand)]
rows = []
for lab, Y in scales:
    for x0 in band_pieces(Y, 12, 120):
        l, D, M, W = piece_params(Y, x0)
        r = residues(Y, x0, l, D)
        delta, sp, sm = delta_exact(r, D, W)
        cum, safe = partial(r, l, D, W, HCAP)
        Hs = stable_H(cum, delta, HCAP)
        hs = np.arange(1, HCAP + 1)
        Sw = c_terms(hs, D, W)
        l1 = float(np.sum(np.sqrt((2*Sw)**2 + 1.0) / D))      # sum |c_h|, h=1..Hcap
        l1_star = None
        if Hs:
            l1_star = float(np.sum(np.sqrt((2*Sw[:Hs])**2 + 1.0) / D)) * 2 + 1.0/D
        rows.append(dict(scale=lab, Y=Y, x0=x0, l=l, D=D, M=M, W=W, delta=delta,
                         Sp=sp, Sm=sm, S=sp+sm, Hstar=Hs, exact_int=bool(safe),
                         final_err=float(abs(cum[-1]-delta)), l1_cap=l1,
                         l1_star=l1_star, lnD=math.log(D),
                         ratio_lnD=(Hs/(l*math.log(D)) if Hs else None),
                         ratio_l=(Hs/l if Hs else None)))
    print(lab, "done", flush=True)
json.dump(dict(Yrand=Yrand, HCAP=HCAP, rows=rows), open("route1_main.json","w"), indent=1)
import statistics as st
for lab,_ in [(s[0],0) for s in scales]:
    sub=[x for x in rows if x["scale"]==lab and x["Hstar"]]
    if not sub: continue
    print("%6s n=%2d  median H*/l = %7.2f   median H*/(l lnD) = %6.3f   max final_err %.2e  l>=20 n=%d"
          % (lab, len(sub), st.median([x["ratio_l"] for x in sub]),
             st.median([x["ratio_lnD"] for x in sub]),
             max(x["final_err"] for x in sub),
             len([x for x in sub if x["l"]>=20])))
print("pieces with no H* inside cap:", len([x for x in rows if x["Hstar"] is None]))
print("all exact int64:", all(x["exact_int"] for x in rows), " Yrand =", Yrand)
